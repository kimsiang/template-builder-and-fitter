"""Build a unit-area, peak-aligned pulse template from isolated calibration traces."""

from __future__ import annotations

import csv
import json
import math
from collections import Counter
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from itertools import groupby
from pathlib import Path
from statistics import fmean, median, pstdev
from tempfile import NamedTemporaryFile
from typing import Iterable

from .core import _samples
from .templates import Template


def _area(shape):
    step = (shape.t_max - shape.t_min) / (len(shape.values) - 1)
    return step * (math.fsum(shape.values) - 0.5*(shape.values[0] + shape.values[-1]))


@contextmanager
def _template_output(path, overwrite):
    """Keep an existing calibration intact until the entire CSV has closed."""
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError("choose a regular output file")
    if overwrite and path.exists():
        stream = NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                                    dir=path.parent, delete=False)
        tmp = Path(stream.name)
        try:
            with stream:
                yield stream
            tmp.chmod(path.stat().st_mode & 0o777)
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)
    else:
        stream = path.open("x", encoding="utf-8", newline="")
        try:
            with stream:
                yield stream
        except BaseException:
            path.unlink(missing_ok=True)
            raise


@dataclass(frozen=True, slots=True)
class PhaseProfile:
    """One populated bin before spline fitting.

    Values are trimmed means of area-normalized ADC excursions. Sample k
    is at k - pre_samples - phase before shifting the spline maximum to zero.
    """
    bin_index: int
    phase: float
    count: int
    values: tuple[float, ...]


@dataclass(frozen=True, slots=True)
class TemplateBuild:
    """Calibration result including the selected phase distribution and cut flow."""
    template: Template
    accepted: int
    rejected: dict[str, int]
    phase_counts: tuple[int, ...]
    settings: TemplateBuilder
    peak_offset: float
    median_noise: float
    # In-memory diagnostics. Keep the portable calibration format unchanged.
    phase_profiles: tuple[PhaseProfile, ...] = ()
    normalization: float = 1.0  # Area of the recentered spline before final rescaling.

    @property
    def area(self):
        return _area(self.template)

    def summary(self):
        return dict(accepted=self.accepted, rejected=dict(self.rejected),
                    input_traces=self.accepted + sum(self.rejected.values()),
                    phase_counts=list(self.phase_counts), area=self.area,
                    peak_offset=self.peak_offset, median_noise=self.median_noise,
                    t_min=self.template.t_min, t_max=self.template.t_max,
                    points=len(self.template.values), settings=asdict(self.settings))

    def save(self, path, *, overwrite=False):
        """Write a portable CSV with the build summary in a comment."""
        path = Path(path)
        metadata = json.dumps(self.summary(), sort_keys=True, allow_nan=False)
        with _template_output(path, overwrite) as stream:
            stream.write("# PulseFit template\n# " + metadata + "\n")
            table = csv.writer(stream, lineterminator="\n")
            table.writerow(("time", "value"))
            shape = self.template
            step = (shape.t_max - shape.t_min) / (len(shape.values) - 1)
            for i, value in enumerate(shape.values):
                table.writerow((shape.t_min + i*step, value))
        return path


def _natural_grid(x, y, start, stop, step_count):
    """Natural cubic interpolation of a strictly increasing nonuniform grid."""
    n = len(x)
    dx = [b-a for a, b in zip(x, x[1:])]
    if min(dx) <= 0:
        raise ValueError("degenerate calibration grid, check sampling phases")
    # Solve for second derivatives with zero curvature at both ends.
    upper, curvature = [0.0]*n, [0.0]*n
    for i in range(1, n-1):
        a, b = dx[i-1], dx[i]
        slope_change = (y[i+1]-y[i])/b - (y[i]-y[i-1])/a
        pivot = 2*(a+b) - a*upper[i-1]
        upper[i] = b / pivot
        curvature[i] = (6*slope_change - a*curvature[i-1]) / pivot
    for i in range(n-2, 0, -1):
        curvature[i] -= upper[i] * curvature[i+1]
    values = []
    i = 0
    for j in range(step_count + 1):
        t = start + j * (stop-start) / step_count
        if t < x[0] or t > x[-1]:
            values.append(0.0)
            continue
        while i < n-2 and x[i+1] < t:
            i += 1
        b = (t-x[i])/dx[i]
        a = 1-b
        correction = (a*(a*a-1)*curvature[i] + b*(b*b-1)*curvature[i+1]) * dx[i]**2 / 6
        values.append(a*y[i] + b*y[i+1] + correction)
    return values


def _trimmed_mean(samples):
    ordered = sorted(samples)
    cut = len(ordered)//10
    return fmean(ordered[cut:len(ordered)-cut])


@dataclass(frozen=True, slots=True)
class TemplateBuilder:
    """Fit-independent calibration from one isolated pulse per waveform.

    CDF timing assumes uniform arrival phase relative to the ADC clock. For
    sparse or phase-locked data choose 'parabolic' and inspect phase coverage.
    All window lengths are in samples. The pedestal region is immediately
    before the integration window. Sign is carried by the fitted scale.
    """
    negative_polarity: bool = False
    baseline_samples: int = 16
    pre_samples: int = 12
    post_samples: int = 68
    phase_bins: int = 10
    min_snr: float = 8.0
    min_height: float = 0.0
    timing: str = "cdf"
    clip_min: float | None = None
    clip_max: float | None = None

    def __post_init__(self):
        if not isinstance(self.negative_polarity, bool):
            raise ValueError("negative_polarity must be a boolean")
        for name in ("baseline_samples", "pre_samples", "post_samples", "phase_bins"):
            v = getattr(self, name)
            lower = 1 if name == "phase_bins" else 2
            if type(v) is not int or v < lower:
                raise ValueError(f"{name} must be an integer of at least {lower}")
        for name in ("min_height", "min_snr", "clip_min", "clip_max"):
            v = getattr(self, name)
            if v is None and name.startswith("clip_"):
                continue
            if isinstance(v, bool) or not isinstance(v, (float, int)) or not math.isfinite(v):
                raise ValueError(f"{name} must be finite")
        if self.min_snr < 0 or self.min_height < 0:
            raise ValueError("height and SNR cuts must be nonnegative")
        if self.clip_min is not None and self.clip_max is not None and self.clip_min >= self.clip_max:
            raise ValueError("clip_min must be less than clip_max")
        if self.timing not in ("cdf", "parabolic"):
            raise ValueError("timing must be cdf or parabolic")

    def _select(self, adc):
        """Apply cuts before using either neighbor of the raw extremum."""
        length = self.pre_samples + self.post_samples + 1
        if len(adc) < self.baseline_samples + length:
            return "too_short"
        low, high = min(adc), max(adc)
        if low == high:
            return "flat"
        if ((self.clip_min is not None and low <= self.clip_min) or
                (self.clip_max is not None and high >= self.clip_max)):
            return "clipped"
        peak = adc.index(low if self.negative_polarity else high)
        start = peak - self.pre_samples
        if start < self.baseline_samples or start + length > len(adc):
            return "edge"
        baseline = adc[start-self.baseline_samples:start]
        pedestal, noise = fmean(baseline), pstdev(baseline)
        sign = -1 if self.negative_polarity else 1
        pulse = [sign*(v-pedestal) for v in adc[start:start+length]]
        if not all(map(math.isfinite, pulse)):
            raise OverflowError("pedestal subtraction overflow")
        k = self.pre_samples
        height = pulse[k]
        if height <= 0 or height < max(self.min_height, self.min_snr*noise):
            return "weak"
        # The extremum search returns the first equal sample. Keep a possible
        # half-sample tie and reject longer plateaus with ambiguous timing.
        if pulse[k+1] == pulse[k+2] == height:
            return "flat_peak"
        # A secondary high lobe after a clear valley suggests pileup. Very
        # close merged pulses still require an isolated calibration sample.
        for side in (pulse[:k][::-1], pulse[k+1:]):
            valley = height
            for v in side:
                valley = min(valley, v)
                if v > 0.30*height and v-valley > max(0.15*height, 5*noise):
                    return "pileup"
        area = math.fsum(pulse)
        if not math.isfinite(area) or area <= 0:
            return "nonpositive_integral"
        left, right = height-pulse[k-1], height-pulse[k+1]
        if not math.isfinite(left+right):
            raise OverflowError("peak curvature overflow")
        if left+right <= 0:
            return "flat_peak"
        # Increases as the true peak moves toward the following sample.
        phase = (2/math.pi * math.atan2(left, right) if self.timing == "cdf"
                 else 0.5*(left-right)/(left+right))
        return phase, tuple(v/area for v in pulse), noise

    def build(self, traces: Iterable[Iterable[float]]) -> TemplateBuild:
        """Train on contiguous ADC arrays from a single channel and pulse type."""
        records, rejected = [], Counter()
        for index, trace in enumerate(traces):
            try:
                record = self._select(_samples(trace, f"trace {index}"))
            except OverflowError as exc:
                raise ValueError(f"trace {index}: calibration arithmetic overflow") from exc
            if isinstance(record, str):
                rejected[record] += 1
            else:
                records.append(record)
        n = len(records)
        if not n:
            raise ValueError(f"no usable calibration pulses, rejection counts {dict(rejected)}")
        if self.timing == "cdf" and n < self.phase_bins:
            raise ValueError("insufficient phase coverage for CDF timing, use fewer bins "
                             "or collect more pulses")
        buckets = [[] for _ in range(self.phase_bins)]
        # Mid-ranks keep identical pseudo-times together. Exclude rejected
        # traces from the cumulative distribution, including clipped peaks.
        records.sort(key=lambda row: row[0])
        rank = 0
        for pseudo, group in groupby(records, key=lambda row: row[0]):
            group = list(group)
            if self.timing == "cdf":
                # Integer division assigns exact bin edges to the upper bin.
                # Reconstructing the rank as phase + 0.5 can round down.
                mid_rank = 2*rank + len(group)
                phase = mid_rank / (2*n) - 0.5
                slot = (mid_rank * self.phase_bins) // (2*n)
            else:
                phase = pseudo
                slot = min(self.phase_bins-1, int((phase+0.5)*self.phase_bins))
            rank += len(group)
            buckets[slot].extend((phase, row[1]) for row in group)
        counts = tuple(map(len, buckets))
        if self.timing == "cdf" and sum(c > 0 for c in counts) < min(3, self.phase_bins):
            raise ValueError("insufficient phase coverage for CDF timing, collect more pulses "
                             "or use timing='parabolic' for synchronized data")

        # Within a phase bin the shift is nearly constant. Robustly average
        # at each sample, then interpolate nonuniform bin centers.
        knots = []
        profiles = []
        for slot, bucket in enumerate(buckets):
            if not bucket:
                continue
            phase = fmean(row[0] for row in bucket)
            columns = zip(*(row[1] for row in bucket))
            means = tuple(_trimmed_mean(column) for column in columns)
            profiles.append(PhaseProfile(slot, phase, len(bucket), means))
            knots.extend((lag - phase, mean)
                         for lag, mean in enumerate(means, -self.pre_samples))
        knots.sort()
        x, y = zip(*knots)
        pre, post = self.pre_samples, self.post_samples
        steps = (pre+post)*100
        grid = _natural_grid(x, y, -pre, post, steps)
        maximum = max(range(len(grid)), key=grid.__getitem__)
        offset = (maximum - 100*pre) / 100
        if abs(offset) > 1.0:
            raise ValueError("unstable template peak, check pulse isolation and polarity")
        # Center the peak to the nearest 0.01 sample. The final representation
        # has zero endpoints and unit signed trapezoidal area in sample units.
        values = _natural_grid(x, y, -pre + offset, post + offset, steps)
        values[0] = values[-1] = 0.0
        total = math.fsum(values) * 0.01
        if not math.isfinite(total) or total <= 0:
            raise ValueError("invalid integrated template, check the chosen window")
        shape = Template(tuple(value/total for value in values), -pre, post)
        return TemplateBuild(shape, n, dict(rejected), counts, self,
                             offset, median(row[2] for row in records), tuple(profiles), total)
