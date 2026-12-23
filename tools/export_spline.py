"""Export an optional ROOT spline to the portable five-column CSV format."""

import argparse
import csv
from pathlib import Path

from pulsefit.builder import _template_output
from pulsefit.templates import _read_root, _sample


def export_spline(source: Path, output: Path, key="masterSpline", *, force=False):
    if output.suffix.lower() != ".csv":
        raise ValueError("choose a .csv destination")
    if output.exists() and output.samefile(source):
        raise ValueError("input and output must be different files")
    coefficients = _read_root(source, key)
    _sample(coefficients, 50000)  # Validate the full grid before touching the output.
    with _template_output(output, force) as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("x", "y", "b", "c", "d"))
        writer.writerows(coefficients)
    return len(coefficients)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--key", default="masterSpline", help="TSpline3 object path")
    parser.add_argument("--force", action="store_true", help="replace an existing CSV")
    args = parser.parse_args()
    try:
        n = export_spline(args.source, args.output, args.key, force=args.force)
    except (ImportError, ValueError, KeyError, OSError) as exc:
        parser.error(str(exc))
    print(f"Exported {n} knots from {args.key} to {args.output}")


if __name__ == "__main__":
    main()
