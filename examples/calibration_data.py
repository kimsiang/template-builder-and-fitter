"""Simulate one channel for template building and independent raw-trace tests.

Run from the project root with python3 -m examples.calibration_data my_data.
Only the calibration directory should be used to build the template.
"""

import argparse
import csv
from pathlib import Path
from random import Random

from pulsefit import TemplateFitter, Waveform


PEDESTAL = 120.0
SIGMA = 1.65
CLIP_LOW = -1000.0
TIMES = tuple(map(float, range(128)))
ERRORS = (SIGMA,) * len(TIMES)
TRAIN_SEED = 7106
TEST_SEED = 7107


def _simulate(fitter, rng, pulses):
    """Digitize pedestal + sum(scale * template(sample - shift)) + noise."""
    adc = []
    for t in TIMES:
        signal = sum(scale * fitter.evaluate(t - shift) for shift, scale in pulses)
        digit = round(PEDESTAL + signal + rng.gauss(0, SIGMA))
        adc.append(max(CLIP_LOW, float(digit)))
    return Waveform(TIMES, tuple(adc), ERRORS)


def generate_calibration(count: int = 400) -> list[Waveform]:
    """Return count isolated negative pulses followed by three quality-control cases.

    One random shift per equal-width bin spans [35, 36) in sample units.
    Scales are uniform from -2800 to -1800 in the bundled template's units.
    """
    if isinstance(count, bool) or not isinstance(count, int) or count < 1:
        raise ValueError("count must be a positive integer")
    rng = Random(TRAIN_SEED)
    fitter = TemplateFitter()
    shifts = [35 + (i + rng.random()) / count for i in range(count)]
    rng.shuffle(shifts)
    traces = [_simulate(fitter, rng, [(shift, rng.uniform(-2800, -1800))])
              for shift in shifts]
    traces.extend([
        Waveform(TIMES, (PEDESTAL,) * len(TIMES), ERRORS),   # flat
        _simulate(fitter, rng, [(1.2, -2200)]),             # peak near left edge
        _simulate(fitter, rng, [(35.4, -5000)]),            # ADC clipping
    ])
    return traces


def generate_raw() -> dict[str, tuple[Waveform, tuple[float, ...], tuple[float, ...]]]:
    """Return independent (waveform, true shifts, signed scales) for two tests.

    Shifts refer to the origin of the supplied shape. They can differ from
    the times of the continuous maxima and from the nearest sample times.
    """
    rng = Random(TEST_SEED)
    fitter = TemplateFitter()
    cases = {
        "single": ((35.28, -2350.),),
        "overlap": ((34.35, -2450.), (39.55, -1420.)),
    }
    raw = {}
    for name, pulses in cases.items():
        shifts, scales = zip(*pulses)
        raw[name] = (_simulate(fitter, rng, pulses), shifts, scales)
    return raw


def write_dataset(folder: str | Path, count: int = 400, overwrite: bool = False) -> Path:
    """Write calibration/*.csv and raw/{single,overlap}.csv. Return the dataset path."""
    target = Path(folder)
    training = generate_calibration(count)
    files = {target / "calibration" / f"pulse_{i:04d}.csv": waveform
             for i, waveform in enumerate(training)}
    for name, (waveform, _, _) in generate_raw().items():
        files[target / "raw" / f"{name}.csv"] = waveform

    # Check both directories before writing. Stale CSVs would contaminate
    # the training sample when the user reads all calibration/*.csv files.
    for directory in (target / "calibration", target / "raw"):
        for path in directory.glob("*.csv"):
            if path not in files or path.is_symlink():
                raise FileExistsError(f"unexpected CSV {path}, choose a fresh destination")
            if not overwrite:
                raise FileExistsError(f"{path} already exists, use --overwrite to replace it")
    for path, waveform in files.items():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w" if overwrite else "x", newline="", encoding="ascii") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("time", "value", "sigma"))
            writer.writerows(zip(waveform.time, waveform.value, waveform.sigma, strict=True))
    return target


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="output directory")
    parser.add_argument("--count", type=int, default=400,
                        help="isolated calibration pulses, plus three quality-control cases")
    parser.add_argument("--overwrite", action="store_true", help="replace matching generated CSVs")
    args = parser.parse_args()
    try:
        target = write_dataset(args.folder, args.count, args.overwrite)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(f"Wrote {args.count + 3} synthetic calibration traces to {target / 'calibration'}")
    print(f"Wrote two independent synthetic test traces to {target / 'raw'}")


if __name__ == "__main__":
    main()
