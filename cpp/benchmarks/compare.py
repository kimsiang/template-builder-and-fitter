"""Compare two Release builds, alternating which one runs first."""

import argparse
import csv
import math
from pathlib import Path
from statistics import median
import subprocess


def measure(executable, template, traces):
    output = subprocess.check_output([executable, template, str(traces)], text=True)
    rows = {}
    for row in csv.DictReader(output.splitlines()):
        name = row["case"]
        elapsed, checksum = float(row["ns_per_trace"]), float(row["checksum"])
        if (int(row["traces"]) != traces or name in rows or
                not math.isfinite(elapsed) or elapsed <= 0 or not math.isfinite(checksum)):
            raise ValueError(f"Invalid timing record from {executable}: {row}")
        rows[name] = elapsed, checksum
    if not rows:
        raise ValueError(f"No timing records from {executable}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("standard", type=Path, help="standard fit_benchmark executable")
    parser.add_argument("eigen", type=Path, help="Eigen fit_benchmark executable")
    parser.add_argument("--template", type=Path, default=Path(__file__).resolve().parents[2]
                        / "data/templates/masterSpline.csv")
    parser.add_argument("--traces", type=int, default=8192, help="traces per case per round")
    parser.add_argument("--rounds", type=int, default=8, help="paired rounds, alternating order")
    args = parser.parse_args()
    if args.rounds < 2 or args.rounds % 2 or args.traces <= 0:
        parser.error("choose a positive even number of rounds and a positive trace count")
    binaries = [args.standard.resolve(), args.eigen.resolve()]
    if binaries[0].samefile(binaries[1]):
        parser.error("supply two different builds")
    results = [[], []]
    for r in range(args.rounds):
        for i in ((0, 1) if r % 2 == 0 else (1, 0)):
            values = measure(binaries[i], args.template, args.traces)
            if results[0]:
                reference = results[0][0]
                if values.keys() != reference.keys():
                    raise ValueError("Benchmark cases differ between runs")
                for name, (_, checksum) in values.items():
                    if not math.isclose(checksum, reference[name][1], rel_tol=1e-10):
                        raise ValueError(f"Fit checksum changed for {name}")
            results[i].append(values)
    print("case,traces_per_round,rounds,standard_ns,eigen_ns,speedup")
    for name in results[0][0]:
        a, b = [median(row[name][0] for row in runs) for runs in results]
        print(f"{name},{args.traces},{args.rounds},{a:.2f},{b:.2f},{a/b:.3f}")


if __name__ == "__main__":
    main()
