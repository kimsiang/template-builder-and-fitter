"""Read uniformly sampled pulse templates and stored ROOT TSpline3 coefficients."""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import TextIO

from ._data import _open_default


@dataclass(frozen=True, slots=True)
class Template:
    """Uniform samples including both limits, in the original amplitude units."""

    values: tuple[float, ...] = field(repr=False)
    t_min: float
    t_max: float

    def __post_init__(self) -> None:
        if isinstance(self.values, (str, bytes)):
            raise ValueError("expected a sequence of numeric samples")
        try:
            values = tuple(map(float, self.values))
            lo, hi = float(self.t_min), float(self.t_max)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError("template samples and bounds must be numeric") from exc
        if len(values) < 2 or not all(map(math.isfinite, values)):
            raise ValueError("a template needs at least two finite samples")
        if not lo < hi or not math.isfinite(hi - lo):
            raise ValueError("template limits must be finite and strictly increasing")
        if not math.isfinite((len(values) - 1) / (hi - lo)):
            raise ValueError("template spacing is too small")
        object.__setattr__(self, "values", values)
        object.__setattr__(self, "t_min", lo)
        object.__setattr__(self, "t_max", hi)


def _read_csv(stream: TextIO) -> list[tuple[float, ...]]:
    rows = []
    width = None
    for line, fields in enumerate(csv.reader(stream, strict=True), 1):
        if not fields or (len(fields) == 1 and not fields[0].strip()):
            continue
        if fields[0].lstrip().startswith("#"):
            continue
        if width is None:
            width = len(fields)
            if width not in (2, 5):
                raise ValueError(f"line {line}: expected time,value or x,y,b,c,d")
            if tuple(map(str.strip, fields)) in (("time", "value"), ("x", "y", "b", "c", "d")):
                continue
        if len(fields) != width:
            raise ValueError(f"line {line}: expected {width} columns")
        try:
            rows.append(tuple(map(float, fields)))
        except ValueError as exc:
            raise ValueError(f"line {line}: expected numeric fields") from exc
    return rows


def _read_root(path: Path, key: str) -> list[tuple[float, ...]]:
    try:
        import uproot
    except ImportError as exc:
        raise ImportError(
            "reading .root templates requires uproot: python -m pip install uproot"
        ) from exc

    with uproot.open(path) as root:
        if key not in root:
            raise ValueError(f"no object named {key!r}")
        spline = root[key]
        classname = getattr(spline, "classname", type(spline).__name__)
        if classname != "TSpline3":
            raise ValueError(f"{key!r} is {classname}, expected TSpline3")
        fields = ("fX", "fY", "fB", "fC", "fD")
        rows = [tuple(float(p.member(f)) for f in fields) for p in spline.member("fPoly")]
        if len(rows) < 2 or len(rows) != spline.member("fNp"):
            raise ValueError(f"{key!r} has an invalid knot count")
        if rows[0][0] != spline.member("fXmin") or rows[-1][0] != spline.member("fXmax"):
            raise ValueError(f"{key!r} has inconsistent spline limits")
    return rows


def _sample(rows: list[tuple[float, ...]], points: int) -> Template:
    if len(rows) < 2:
        raise ValueError("at least two data rows required")
    for i, row in enumerate(rows):
        if not all(map(math.isfinite, row)):
            raise ValueError(f"data row {i + 1}: non-finite value")
        if i and row[0] <= rows[i - 1][0]:
            raise ValueError(f"data row {i + 1}: times must increase strictly")

    lo, hi = rows[0][0], rows[-1][0]
    sampled = len(rows[0]) == 2
    if sampled:
        points = len(rows)
    elif not isinstance(points, int) or points < 2:
        raise ValueError("points must be an integer of at least 2")
    step = (hi - lo) / (points - 1)
    if not math.isfinite(step) or step <= 0:
        raise ValueError("invalid template spacing")

    if sampled:
        # Compare offsets, so a large timestamp origin cannot hide a missing
        # sample. Reject ambiguous grids once rounding spans a quarter step.
        tolerance = min(step / 4, 1e-8 * step + max(math.ulp(lo), math.ulp(hi)))
        for i, (x, _) in enumerate(rows):
            if abs((x - lo) - i * step) > tolerance:
                raise ValueError("time,value template must be evenly spaced")
        return Template(tuple(row[1] for row in rows), lo, hi)

    # Reproduce the module's TSpline3::Eval grid. Only the first n-1 knots
    # start intervals, so even the last sample uses the penultimate knot.
    interval = 0
    values = []
    previous = -math.inf
    for i in range(points):
        x = lo + i * step
        if x <= previous:
            raise ValueError("spline grid spacing is too small for the time coordinates")
        previous = x
        while interval + 2 < len(rows) and x > rows[interval + 1][0]:
            interval += 1
        x0, y, b, c, d = rows[interval]
        dx = x - x0
        values.append(y + dx * (b + dx * (c + dx * d)))
    return Template(tuple(values), lo, hi)


def load_template(
    path: str | Path | None = None, *, key: str = "masterSpline", points: int = 50000
) -> Template:
    """Read the bundled pulse shape, a CSV, or a ROOT file with optional uproot.

    Uniform time,value samples pass through unchanged. The points argument
    applies to x,y,b,c,d spline coefficients and ROOT TSpline3 objects.
    The key selects the object in a ROOT file only. CSV headers are optional.
    """
    if path is None:
        with _open_default() as stream:
            return _sample(_read_csv(stream), points)
    source = Path(path)
    try:
        if source.suffix.lower() == ".root":
            rows = _read_root(source, key)
        else:
            with source.open("r", encoding="utf-8-sig", newline="") as stream:
                rows = _read_csv(stream)
        return _sample(rows, points)
    except (ValueError, csv.Error) as exc:
        raise ValueError(f"{source}: {exc}") from exc
