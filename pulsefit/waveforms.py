"""CSV waveform input and the bundled synthetic pileup example."""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, replace
from pathlib import Path
from typing import TextIO

from .core import FitResult, TemplateFitter, _samples, _sigmas
from .finder import FinderOptions


@dataclass(frozen=True, slots=True)
class Waveform:
    """ADC values and uncertainties at strictly increasing sample coordinates.

    Inputs are copied to immutable tuples. A common scalar sigma is expanded
    to one uncertainty per ADC sample. Times and fit seeds are in sample units.
    """

    time: tuple[float, ...]
    value: tuple[float, ...]
    sigma: tuple[float, ...]

    def __post_init__(self):
        # Normalize arrays, generators and lists here so a caller cannot mutate
        # the trace between fitting and plotting, or exhaust it on the first fit.
        time = tuple(_samples(self.time, "sample times"))
        value = tuple(_samples(self.value))
        if not time or len(time) != len(value):
            raise ValueError("provide one time per ADC value")
        if any(b <= a for a, b in zip(time, time[1:])):
            raise ValueError("sample times must increase strictly")
        object.__setattr__(self, "time", time)
        object.__setattr__(self, "value", value)
        object.__setattr__(self, "sigma", tuple(_sigmas(self.sigma, len(value))))

    def fit(self, fitter: TemplateFitter, guesses=None, *, options: FinderOptions | None = None) -> FitResult:
        """Use supplied coordinates for seeded fits and restore the offset after search."""
        if guesses is not None:
            if options is not None:
                raise ValueError("search options cannot be combined with initial guesses")
            return fitter.fit(self.value, guesses, sigma=self.sigma, sample_times=self.time)
        origin = self.time[0]
        if any(abs((t - origin) - i) > 1e-8 for i, t in enumerate(self.time)):
            raise ValueError("automatic search needs unit sample spacing, use --times for gaps")
        result = fitter.find(self.value, sigma=self.sigma, options=options)
        return replace(result, times=tuple(origin + t for t in result.times)) if origin else result


def _read_waveform(stream, noise):
    rows = []
    width = None
    lines = (line.removeprefix("\ufeff") if i == 0 else line for i, line in enumerate(stream))
    reader = csv.reader(lines, strict=True)
    for fields in reader:
        if not fields or (len(fields) == 1 and not fields[0].strip()) or fields[0].lstrip().startswith("#"):
            continue
        if width is None:
            width = len(fields)
            if width not in (1, 2, 3):
                raise ValueError("expected value, time,value or time,value,sigma")
            if width == 3 and noise is not None:
                raise ValueError("use either a sigma column or a common noise level")
            if tuple(map(str.strip, fields)) in (("value",), ("time", "value"), ("time", "value", "sigma")):
                continue
        if len(fields) != width:
            raise ValueError(f"line {reader.line_num} has inconsistent field count")
        try:
            row = list(map(float, fields))
        except ValueError as exc:
            raise ValueError(f"line {reader.line_num} requires numeric fields") from exc
        if width == 1:
            row.insert(0, float(len(rows)))
        if width < 3:
            row.append(1.0 if noise is None else float(noise))
        if not all(map(math.isfinite, row)) or row[2] <= 0:
            raise ValueError(f"line {reader.line_num} needs finite data and positive sigma")
        if rows and row[0] <= rows[-1][0]:
            raise ValueError(f"sample times must increase at line {reader.line_num}")
        rows.append(row)
    if not rows:
        raise ValueError("empty waveform")
    return Waveform(*zip(*rows))


def read_waveform(source: str | Path | TextIO, *, noise: float | None = None) -> Waveform:
    """Read value, time/value or time/value/sigma columns from CSV.

    Coordinates are sample numbers, including any offset or gaps. If time is
    omitted, the first row is sample zero. Missing sigma defaults to 1 ADC.
    """
    if hasattr(source, "read"):
        return _read_waveform(source, noise)
    with Path(source).open(encoding="utf-8-sig", newline="") as stream:
        return _read_waveform(stream, noise)


def demo_trace() -> Waveform:
    """Synthetic example. Injected times 28.25 and 33.65, scales 1600 and 630."""
    adc = (
        125, 121, 123, 127, 124, 126, 125, 126, 126, 127, 124, 125, 122, 126, 126, 125, 125,
        125, 127, 126, 123, 126, 126, 124, 123, 140, 270, 508, 641, 587, 421, 298, 318, 376,
        383, 311, 224, 167, 143, 136, 126, 115, 104, 100, 100, 100, 101, 97, 96, 94, 90, 88,
        91, 87, 90, 92, 92, 101, 104, 107, 109, 117, 112, 117, 120, 118, 118, 117, 114, 117,
        117, 119, 118, 117, 116, 117, 116, 110, 111, 110, 110, 112, 115, 115, 118, 117, 119,
        124, 122, 123, 125, 124, 122, 126, 124, 123, 123, 123, 124, 125, 124, 125, 126, 126,
        126, 126, 125, 123, 126, 123, 126, 123, 129, 124, 125, 124, 121, 127, 128, 123, 126,
        124, 125, 127, 127, 121, 124, 122
    )
    return Waveform(tuple(map(float, range(len(adc)))), tuple(map(float, adc)), (1.65,) * len(adc))
