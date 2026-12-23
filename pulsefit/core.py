"""Weighted template fits in standard Python, based on Aaron Fienberg's 2016 algorithm."""

from __future__ import annotations

from collections.abc import Mapping, Set
from dataclasses import dataclass, field
from functools import lru_cache
from math import isfinite, sqrt
from operator import index
from typing import Iterable, TYPE_CHECKING

from ._linear import dot, inverse_positive_definite, solve
from .templates import Template, load_template

if TYPE_CHECKING:
    from .finder import FinderOptions

Vector = tuple[float, ...]


@dataclass(frozen=True, slots=True)
class FitResult:
    """One fit, including independent copies of its diagnostics.

    chi2 follows the original convention of chi-square per degree of freedom.
    Covariance order is all times, all signed scales, then the pedestal.
    Residuals are (data - model) / sigma. Only use a converged result for analysis.
    """
    status: str
    times: Vector = ()
    scales: Vector = ()
    pedestal: float | None = None
    chi2: float | None = None
    ndof: int = 0
    iterations: int = 0
    residuals: Vector = field(default=(), repr=False)
    model: Vector = field(default=(), repr=False)
    covariance: tuple[Vector, ...] = field(default=(), repr=False)

    @property
    def converged(self) -> bool:
        return self.status == "ok"

    @property
    def reduced_chi2(self) -> float | None:
        return self.chi2

    @property
    def time_errors(self) -> Vector:
        return tuple(sqrt(row[i]) for i, row in enumerate(self.covariance[:len(self.times)]))

    @property
    def scale_errors(self) -> Vector:
        k = len(self.times)
        return tuple(sqrt(row[i]) for i, row in enumerate(self.covariance[k:2*k], k))

    def as_dict(self, *, diagnostics: bool = False) -> dict:
        """Return JSON-compatible results using the standalone CLI field names."""
        result = dict(status=self.status, converged=self.converged, iterations=self.iterations)
        if self.times:
            result.update(times=list(self.times), scales=list(self.scales), pedestal=self.pedestal,
                          ndof=self.ndof, reduced_chi2=self.chi2)
            if diagnostics:
                result.update(model=list(self.model), weighted_residuals=list(self.residuals))
                if self.covariance:
                    result["covariance"] = [list(row) for row in self.covariance]
        return result


def _samples(values, name="trace"):
    if isinstance(values, (str, bytes, Mapping, Set)) or getattr(values, "ndim", 1) != 1:
        raise ValueError(f"{name} must be a sequence of real numbers")
    try:
        result = []
        for v in values:
            # Some array libraries silently discard imaginary components or
            # squeeze length-one dimensions when a sample is cast to float.
            if type(v) is not float and type(v) is not int:
                if getattr(v, "ndim", 0) or getattr(getattr(v, "dtype", None), "kind", None) == "c":
                    raise ValueError
            result.append(float(v))
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError(f"{name} must be a sequence of real numbers") from exc
    if not all(map(isfinite, result)):
        raise ValueError(f"{name} must contain only finite values")
    return result


def _scalar_or_list(value, name):
    try:
        iterator = iter(value)
    except TypeError:
        return _samples([value], name)[0]
    if isinstance(value, (str, bytes, Mapping, Set)):
        raise ValueError(f"{name} must be numeric")
    return _samples(iterator, name)


def _sigmas(sigma, n):
    errors = _scalar_or_list(sigma, "sigma")
    if isinstance(errors, float):
        # Validate before broadcasting, even for an empty trace.
        if errors <= 0:
            raise ValueError("sigma must be positive")
        return [errors] * n
    if len(errors) != n or any(s <= 0 for s in errors):
        raise ValueError("provide a positive sigma or one positive sigma per sample")
    return errors


def _iterations(value):
    try:
        number = index(value)
    except TypeError as exc:
        raise ValueError("max_iterations must be a nonnegative integer") from exc
    if isinstance(value, bool) or number < 0:
        raise ValueError("max_iterations must be a nonnegative integer")
    return number


def _derivative(values, step):
    data = [(values[1] - values[0]) / step]
    data.extend((values[i+1] - values[i-1]) / (2 * step) for i in range(1, len(values)-1))
    data.append((values[-1] - values[-2]) / step)
    if not all(map(isfinite, data)):
        raise ValueError("template derivative overflow")
    return tuple(data)


def _prepare(template):
    intervals = len(template.values) - 1
    width = template.t_max - template.t_min
    density = intervals / width
    step = width / intervals
    if not isfinite(density) or step <= 0:
        raise ValueError("template grid spacing is out of range")
    derivative = _derivative(template.values, step)
    return template, density, derivative, _derivative(derivative, step)


@lru_cache(maxsize=1)
def _default_shape():
    # The sampled template and its two derivative tables are all immutable.
    return _prepare(load_template())


class TemplateFitter:
    """Reuse a sampled template for seeded fits and automatic pulse searches."""

    def __init__(self, template: Template | None = None, *,
                 accuracy: float = 1e-4, max_iterations: int = 200):
        self.accuracy = accuracy
        self.max_iterations = max_iterations
        self.template = template

    @property
    def template(self) -> Template:
        """Active pulse shape. Assign a Template to update all interpolation tables."""
        return self._template

    @template.setter
    def template(self, template: Template | None):
        if template is not None and not isinstance(template, Template):
            raise TypeError("pass a Template or use TemplateFitter.from_file(path)")
        shape = _default_shape() if template is None else _prepare(template)
        self._template, self._density, self._d1, self._d2 = shape

    @property
    def accuracy(self) -> float:
        return self._accuracy

    @accuracy.setter
    def accuracy(self, value: float):
        message = "accuracy must be positive and finite"
        try:
            accuracy = float(value)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(message) from exc
        if isinstance(value, bool) or not isfinite(accuracy) or accuracy <= 0:
            raise ValueError(message)
        self._accuracy = accuracy

    @property
    def max_iterations(self) -> int:
        return self._max_iterations

    @max_iterations.setter
    def max_iterations(self, value: int):
        self._max_iterations = _iterations(value)

    @classmethod
    def from_file(cls, path, *, key="masterSpline", points=50000, **kwargs):
        """Open a template CSV or, with optional uproot, a ROOT TSpline3."""
        return cls(load_template(path, key=key, points=points), **kwargs)

    def _sample(self, t):
        shape = self._template
        if not shape.t_min < t < shape.t_max:
            return 0.0, 0.0, 0.0
        pos = (t - shape.t_min) * self._density
        low = min(int(pos), len(shape.values) - 2)
        frac = pos - low
        a, b, c = shape.values, self._d1, self._d2
        return (a[low] + (a[low+1] - a[low]) * frac,
                b[low] + (b[low+1] - b[low]) * frac,
                c[low] + (c[low+1] - c[low]) * frac)

    def evaluate(self, relative_time: float) -> float:
        """Template value at a shift relative to the pulse origin."""
        t = float(relative_time)
        if not isfinite(t):
            raise ValueError("relative_time must be finite")
        return self._sample(t)[0]

    def find(self, trace: Iterable[float], *, sigma=1.0,
             options: FinderOptions | None = None) -> FitResult:
        """Search a contiguous waveform, starting at sample zero, for pileup."""
        from .finder import find_pulses
        return find_pulses(self, trace, sigma=sigma, options=options)

    def fit(self, trace: Iterable[float], guesses: float | Iterable[float], *,
            sigma: float | Iterable[float] = 1.0, sample_times: Iterable[float] | None = None,
            max_iterations: int | None = None) -> FitResult:
        """Fit one pulse per time guess with a common pedestal.

        Keep original sample times when omitting clipped data. A zero update
        limit returns a fixed-time probe with status 'iteration_limit'.
        Large sample offsets are removed for the numerical solve. The
        precision of returned absolute times is limited by float spacing.
        """
        data = _samples(trace)
        times = _scalar_or_list(guesses, "guesses")
        if isinstance(times, float):
            times = [times]
        n, k = len(data), len(times)
        ndof = n - 2*k - 1
        if not k or ndof <= 0:
            raise ValueError("need at least one pulse and N > 2*pulses + 1")
        x = list(range(n)) if sample_times is None else _samples(sample_times, "sample times")
        if len(x) != n or any(b <= a for a, b in zip(x, x[1:])):
            raise ValueError("provide one strictly increasing time per sample")
        # A large timestamp can swallow a sub-sample Newton update. Translate
        # toward zero using the nearer endpoint, preserving small differences.
        origin = x[0] if x[0] > 0 else min(0, x[-1])
        if origin:
            x = [coord - origin for coord in x]
            times = [t - origin for t in times]
            if not all(map(isfinite, times)):
                raise ValueError("relative time guesses overflow")
        limit = self.max_iterations if max_iterations is None else _iterations(max_iterations)
        errors = _sigmas(sigma, n)
        w = [1.0 / s for s in errors]
        y = [v * weight for v, weight in zip(data, w)]
        if not all(map(isfinite, y)) or not all(map(isfinite, w)):
            raise ValueError("weighted inputs overflow")
        if min(data) == max(data):
            return FitResult("flat_trace", ndof=ndof)

        for iteration in range(1, limit + 2):
            # Design rows and first/second template derivatives at each time.
            design, d, dd = [], [], []
            for t in times:
                vals, first, second = [], [], []
                for coord, weight in zip(x, w):
                    value, slope, curve = self._sample(coord - t)
                    vals.append(value * weight)
                    first.append(slope * weight)
                    second.append(curve * weight)
                design.append(vals)
                d.append(first)
                dd.append(second)
            design.append(w)
            linear = [[dot(a, b) for b in design] for a in design]
            coeff = solve(linear, [dot(row, y) for row in design])
            if coeff is None:
                return FitResult("singular_linear_system", ndof=ndof, iterations=iteration)
            residual = tuple(obs - dot(column, coeff) for obs, column in zip(y, zip(*design)))
            if not all(map(isfinite, residual)):
                return FitResult("nonfinite_fit", ndof=ndof, iterations=iteration)

            if iteration > limit:
                status, cov = "iteration_limit", ()
                break

            # Original Newton time block, including the residual curvature.
            timing = [[coeff[i] * dot(d[i], d[j]) * coeff[j] for j in range(k)]
                      for i in range(k)]
            for i in range(k):
                timing[i][i] -= coeff[i] * dot(dd[i], residual)
            step = solve(timing, [-coeff[i] * dot(d[i], residual) for i in range(k)])
            if step is None:
                return FitResult("singular_time_system", ndof=ndof, iterations=iteration)
            if max(map(abs, step)) < self.accuracy:
                cross = [[-coeff[i] * dot(d[i], row) for row in design] for i in range(k)]
                hessian = [a + b for a, b in zip(timing, cross)]
                hessian.extend(list(a) + b for a, b in zip(zip(*cross), linear))
                cov = inverse_positive_definite(hessian)
                if cov is None:
                    return FitResult("non_minimum", ndof=ndof, iterations=iteration)
                status = "ok"
                break
            times = [t + dt for t, dt in zip(times, step)]
            if not all(map(isfinite, times)):
                return FitResult("nonfinite_fit", ndof=ndof, iterations=iteration)

        chi2 = dot(residual, residual) / ndof
        # Recover the prediction directly. Subtracting an unweighted residual
        # from a very large, low-weight outlier can erase the model entirely.
        model = tuple(dot(column, coeff) / weight for column, weight in zip(zip(*design), w))
        absolute_times = tuple(t + origin for t in times)
        if not isfinite(chi2) or not all(map(isfinite, model)) or not all(map(isfinite, absolute_times)):
            return FitResult("nonfinite_fit", ndof=ndof, iterations=iteration)
        return FitResult(status=status, times=absolute_times, scales=tuple(coeff[:-1]),
                         pedestal=coeff[-1], chi2=chi2, ndof=ndof, iterations=iteration,
                         residuals=residual, model=model, covariance=cov)
