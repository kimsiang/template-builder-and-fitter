"""Rebuild a Monte Carlo event table from a learned template, using worker processes."""
import argparse
import csv
import gzip
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import monotonic
import pulsefit as pf
from .experiment import CHECKS, check_trial, clock_offset, design, trial


def init(path):
    global model, offset
    model = pf.TemplateFitter.from_file(path)
    offset = clock_offset(model)


def batch(job):
    function, settings, first, end = job
    return [function(model, offset, *settings, k) for k in range(first, end)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("template", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("-j", type=int, default=4, help="number of workers")
    parser.add_argument("--check", action="store_true", help="run independent retry validation")
    args = parser.parse_args()
    if args.template.resolve() == args.output.resolve():
        parser.error("Choose an output path different from the template.")
    if not args.output.name.endswith(".csv.gz"):
        parser.error("Please use a .csv.gz output filename.")
    if args.j < 1:
        parser.error("Use one or more workers.")
    fn, settings = (check_trial, CHECKS) if args.check else (trial, design())
    jobs = [(fn, conditions, k, min(k+50, n)) for *conditions, n in settings
            for k in range(0, n, 50)]
    start = monotonic()
    done = 0
    tmp = args.output.with_suffix(".gz.partial")
    if tmp.resolve() == args.template.resolve():
        parser.error("The temporary file would overwrite the template.")
    with ProcessPoolExecutor(args.j, initializer=init, initargs=(args.template,)) as pool:
        with gzip.open(tmp, "wt", encoding="utf8", newline="", compresslevel=5) as stream:
            for rows in pool.map(batch, jobs):
                if not done:
                    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                    writer.writeheader()
                writer.writerows(rows)
                done += len(rows)
                if done % 1000 == 0:
                    print(f"{done} trials in {monotonic()-start:.2f}s", flush=True)
    tmp.replace(args.output)
    print(f"Completed {done} trials in {monotonic()-start:.2f}s")


if __name__ == "__main__":
    main()
