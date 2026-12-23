"""Automatic pulse finding adapted from Aaron Fienberg's TemplateFitApplier."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from math import isfinite
from numbers import Integral, Real

from .core import FitResult, TemplateFitter, _samples, _sigmas


@dataclass(frozen=True, slots=True)
class FinderOptions:
    """Selection cuts for a contiguous waveform.

    The peak cutoff is an absolute ADC level. Positive peaks must exceed it
    and negative peaks must fall below it. The residual cutoff is in ADC,
    even when using per-sample uncertainties. Times are in sample periods.
    The wiggle room bounds movement from the primary peak, and twice this
    value bounds movement from each seed in a joint fit. Dead time is the
    minimum separation between fitted pulses. Each scale must pass the
    absolute cutoff. Each additional pulse must exceed the ratio cutoff
    relative to the first detected pulse. The pulse cap includes the primary.
    """

    negative_polarity: bool = False
    peak_cutoff: float = -1625.0
    wiggle_room: float = 2.0
    residual_cutoff: float = 10.0
    ratio_cutoff: float = 0.025
    scale_cutoff: float = 30.0
    dead_time: float = 3.0
    max_pulses: int = 8

    def __post_init__(self) -> None:
        if not isinstance(self.negative_polarity, bool):
            raise ValueError("negative_polarity must be a boolean")
        if (not isinstance(self.max_pulses, Integral) or isinstance(self.max_pulses, bool)
                or self.max_pulses < 1):
            raise ValueError("max_pulses must be a positive integer")
        object.__setattr__(self, "max_pulses", int(self.max_pulses))
        for name in ("peak_cutoff", "wiggle_room", "residual_cutoff", "ratio_cutoff",
                     "scale_cutoff", "dead_time"):
            value = getattr(self, name)
            if not isinstance(value, Real) or isinstance(value, bool):
                raise ValueError(f"{name} must be a finite number")
            try:
                finite = isfinite(value)
            except OverflowError:
                finite = False
            if not finite:
                raise ValueError(f"{name} must be a finite number")
            # Cast fixed-width detector values before applying polarity.
            if type(value) not in (int, float):
                object.__setattr__(self, name, float(value))
        if self.wiggle_room <= 0:
            raise ValueError("wiggle_room must be positive")
        if min(self.residual_cutoff, self.scale_cutoff, self.dead_time) < 0:
            raise ValueError("residual_cutoff, scale_cutoff and dead_time must be nonnegative")
        if not 0 <= self.ratio_cutoff <= 1:
            raise ValueError("ratio_cutoff must be between 0 and 1")


def _accept_pileup(result: FitResult, seeds: tuple[float, ...], n: int,
                   cfg: FinderOptions, sign: int) -> bool:
    if not result.converged:
        return False
    for i, (time, scale, seed) in enumerate(zip(result.times, result.scales, seeds, strict=True)):
        if not 0 <= time < n or abs(time - seed) >= 2 * cfg.wiggle_room:
            return False
        if sign * scale <= cfg.scale_cutoff:
            return False
        # The raw extremum can be a weaker pulse superposed on a tail.
        # Compare only additional pulses to this primary.
        if i and scale / result.scales[0] <= cfg.ratio_cutoff:
            return False
        if any(abs(time - other) < cfg.dead_time for other in result.times[:i]):
            return False
    return True


def find_pulses(fitter: TemplateFitter, trace: Iterable[float], *,
                sigma: float | Iterable[float] = 1.0,
                options: FinderOptions | None = None) -> FitResult:
    """Fit one or more pulses on samples numbered 0, 1, ..., N-1.

    The primary pulse comes first, followed by pulses in discovery order.
    Scales retain their signs. A rejected trace returns a failed result with
    a status and empty times. Pass explicit seeds to fitter.fit for gaps in
    the trace or nonuniform sample times.
    """
    cfg = FinderOptions() if options is None else options
    if not isinstance(cfg, FinderOptions):
        raise TypeError("options must be a FinderOptions instance")
    values = _samples(trace)
    n = len(values)
    errors = _sigmas(sigma, n)
    if n < 4:
        return FitResult(status="too_few_samples")
    low, high = min(values), max(values)
    if low == high:
        return FitResult(status="flat_trace")
    sign = -1 if cfg.negative_polarity else 1
    extreme = low if cfg.negative_polarity else high
    if sign * extreme <= sign * cfg.peak_cutoff:
        return FitResult(status="below_peak_cutoff")
    peak = values.index(extreme)
    if peak <= cfg.wiggle_room or peak + cfg.wiggle_room >= n:
        return FitResult(status="peak_near_edge")

    # For p pulses, the number of degrees of freedom n - 2p - 1 must be positive.
    limit = min(cfg.max_pulses, (n - 2) // 2)
    best = FitResult(status="no_accepted_fit")
    for seed in (peak, peak + 1, peak - 1):
        if not 0 <= seed < n:
            continue
        fit = fitter.fit(values, seed, sigma=errors)
        if (fit.converged and abs(fit.times[0] - peak) < cfg.wiggle_room
                and sign * fit.scales[0] > cfg.scale_cutoff):
            best = fit
            break
    if limit == 1:
        return best

    # Overlap can pull the fitted time away from the extremum. A fixed-time
    # probe supplies residuals for seeding only, never an accepted solution.
    basis = best
    if not best.converged or abs(best.times[0] - peak) > 1:
        basis = fitter.fit(values, peak, sigma=errors, max_iterations=0)
        if not basis.times or len(basis.residuals) != n:
            return best

    while len(basis.times) < limit:
        candidate = None
        strongest = cfg.residual_cutoff
        for i, residual in enumerate(basis.residuals):
            # Even at zero dead time the raw extremum is already seeded.
            if i == peak or abs(i - peak) < cfg.dead_time:
                continue
            adc = sign * residual * errors[i]  # Undo weighting before the ADC cut.
            if adc > strongest:
                strongest, candidate = adc, i
        if candidate is None:
            break

        for seed in (candidate, candidate + 1, candidate - 1):
            if not 0 <= seed < n or seed in basis.times:
                continue
            seeds = (*basis.times, float(seed))
            fit = fitter.fit(values, seeds, sigma=errors)
            if _accept_pileup(fit, seeds, n, cfg, sign):
                best = basis = fit
                break
        else:
            break  # All retries failed. Keep the previous fit and diagnostics.
    return best
