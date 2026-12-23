"""Optional, data-only second start for a poorly described isolated hit."""

from __future__ import annotations

from math import isclose, isfinite
from typing import Iterable

from .core import FitResult, TemplateFitter, _samples, _sigmas
from .finder import FinderOptions, _accept_pileup


def retry_single(fitter: TemplateFitter, trace: Iterable[float], fit: FitResult, *,
                 sigma: float | Iterable[float] = 1.0,
                 options: FinderOptions | None = None,
                 chi2_limit: float = 5.0) -> FitResult:
    """Try a two-pulse restart after fitter.find on a zero-based trace.

    Use the same trace, template, sigma and finder options as the original
    search. Candidate seeds come from the raw extremum and strongest eligible
    signed ADC residual. Return the original object unless an accepted pair
    replaces a single whose reduced chi-square exceeds chi2_limit. The limit
    is a study setting that needs independent calibration on detector data.
    """
    cfg = FinderOptions() if options is None else options
    if not isinstance(cfg, FinderOptions) or not isinstance(fit, FitResult):
        raise TypeError("expected FinderOptions and FitResult")
    if isinstance(chi2_limit, bool) or not isfinite(chi2_limit) or chi2_limit <= 0:
        raise ValueError("chi2_limit must be finite and positive")
    if not fit.converged or len(fit.times) != 1 or cfg.max_pulses < 2:
        return fit
    if fit.chi2 is None or not isfinite(fit.chi2):
        raise ValueError("the single-pulse fit is missing fit quality")
    if fit.chi2 <= chi2_limit:
        return fit

    values = _samples(trace)
    n = len(values)
    errors = _sigmas(sigma, n)
    if n != len(fit.residuals) or n != len(fit.model):
        raise ValueError("use the same trace as the original search")
    if n <= 5:  # A two-pulse fit needs at least one residual degree of freedom.
        return fit
    if any(not isclose(y, m + e*r, rel_tol=1e-10, abs_tol=1e-8)
           for y, m, e, r in zip(values, fit.model, errors, fit.residuals)):
        raise ValueError("trace or noise does not match the original search")
    sign = -1 if cfg.negative_polarity else 1
    extreme = min(values) if sign < 0 else max(values)
    peak = values.index(extreme)
    if (sign * extreme <= sign * cfg.peak_cutoff or sign * fit.scales[0] <= 0 or
            peak <= cfg.wiggle_room or peak + cfg.wiggle_room >= n):
        return fit

    # Pulls must be unweighted BEFORE ranking candidates with unequal errors.
    strongest, candidate = cfg.residual_cutoff, None
    for i, (r, e) in enumerate(zip(fit.residuals, errors)):
        if i == peak or abs(i - peak) < cfg.dead_time:
            continue
        height = sign * r * e
        if height > strongest:
            strongest, candidate = height, i
    if candidate is None:
        return fit

    seeds = (peak, candidate)
    alternative = fitter.fit(values, seeds, sigma=errors)
    if (_accept_pileup(alternative, seeds, n, cfg, sign)
            and alternative.chi2 <= chi2_limit):
        return alternative
    return fit
