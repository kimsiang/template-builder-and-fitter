"""Regenerate the synthetic reference waveforms using only the standard library."""

import argparse
from bisect import bisect_left
import csv
from io import StringIO
from pathlib import Path
import random


EXAMPLES = Path(__file__).resolve().parent
SPLINE = EXAMPLES.parent / "pulsefit" / "data" / "masterSpline.csv"

# Gaussian RNG seed, pedestal, noise cycle, (time, signed scale) pairs, omitted samples.
CASES = {
    "positive": (7101, 100, (1.65,), ((30.25, 1300),), ()),
    "negative": (7102, -1470, (1.5,), ((33.7, -1160),), ()),
    "overlap": (7103, 125, (1.65,), ((28.25, 1600), (33.65, 630)), ()),
    "gapped": (7104, 203, (1.1, 1.5, 2.2, 1.7), ((32.3, 2000),),
               (12, 31, 32, 33, 57, 58, 92)),
}


def read_shape():
    """Evaluate the stored cubic directly, independently of the fitter's grid."""
    with SPLINE.open(newline="", encoding="utf-8") as stream:
        rows = csv.reader(stream)
        if next(rows) != ["x", "y", "b", "c", "d"]:
            raise ValueError("Expected a table of cubic coefficients")
        knots = [tuple(map(float, row)) for row in rows]
    x = [knot[0] for knot in knots]

    def shape(t):
        if not x[0] < t < x[-1]:
            return 0.0
        origin, y, b, c, d = knots[bisect_left(x, t) - 1]
        u = t - origin
        return y + u * (b + u * (c + u * d))

    return shape


def generate_csv(shape, seed, pedestal, noise, pulses, omitted):
    buffer = StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(("time", "value", "sigma"))
    rng = random.Random(seed)
    for sample in range(128):
        sigma = noise[sample % len(noise)]
        mean = pedestal + sum(scale * shape(sample - time) for time, scale in pulses)
        adc = round(mean + rng.gauss(0, sigma))
        # Omit the masked samples only after drawing their noise.
        if sample not in omitted:
            writer.writerow((sample, adc, sigma))
    return buffer.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=EXAMPLES / "traces",
                        help="Directory of waveform CSV files (default examples/traces)")
    parser.add_argument("--check", action="store_true",
                        help="Compare with existing traces without writing")
    args = parser.parse_args()
    shape = read_shape()
    if not args.check:
        args.output.mkdir(parents=True, exist_ok=True)
    for name, parameters in CASES.items():
        path = args.output / f"{name}.csv"
        text = generate_csv(shape, *parameters)
        if args.check:
            if not path.is_file() or path.read_text(encoding="utf-8") != text:
                parser.error(f"Missing or different waveform at {path}")
            print(f"Matched {path.name}")
        else:
            path.write_text(text, encoding="utf-8", newline="")
            print(f"Wrote {path}")


if __name__ == "__main__":
    main()
