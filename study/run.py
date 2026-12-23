"""Rebuild a Monte Carlo event table from a learned template, using worker processes."""
import argparse
import csv
import gzip
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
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


def write_batches(path, batches, *, force=False):
    """Publish a complete CSV atomically. Keep existing results on a failed run."""
    path = Path(path)
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError("choose a regular output file")
    if not force and path.exists():
        raise FileExistsError(f"{path} exists, use --force to replace it")
    start, done = monotonic(), 0
    with TemporaryDirectory(dir=path.parent) as folder:
        tmp = Path(folder) / "events.csv.gz"
        with gzip.open(tmp, "wt", encoding="utf8", newline="", compresslevel=5) as stream:
            for rows in batches:
                if not rows:
                    raise ValueError("empty trial batch")
                if not done:
                    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                    writer.writeheader()
                writer.writerows(rows)
                done += len(rows)
                if done % 1000 == 0:
                    print(f"{done} trials in {monotonic()-start:.2f}s", flush=True)
        if not done:
            raise ValueError("empty study")
        if force:
            tmp.replace(path)
        else:
            os.link(tmp, path)
    return done


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("template", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("-j", type=int, default=4, help="number of workers")
    parser.add_argument("--check", action="store_true", help="run independent retry validation")
    parser.add_argument("--force", action="store_true", help="replace an existing output")
    args = parser.parse_args(argv)
    if not args.template.is_file():
        parser.error("Choose a readable template file.")
    if args.output.exists() and args.template.samefile(args.output):
        parser.error("Choose an output path different from the template.")
    if not args.output.name.endswith(".csv.gz"):
        parser.error("Please use a .csv.gz output filename.")
    if args.j < 1:
        parser.error("Use one or more workers.")
    fn, settings = (check_trial, CHECKS) if args.check else (trial, design())
    jobs = [(fn, conditions, k, min(k+50, n)) for *conditions, n in settings
            for k in range(0, n, 50)]
    start = monotonic()
    try:
        # Defer task submission until all output checks have passed.
        def batches():
            with ProcessPoolExecutor(args.j, initializer=init, initargs=(args.template,)) as pool:
                yield from pool.map(batch, jobs)
        done = write_batches(args.output, batches(), force=args.force)
    except (OSError, ValueError, RuntimeError, ImportError) as exc:
        parser.error(str(exc))
    print(f"Completed {done} trials in {monotonic()-start:.2f}s")


if __name__ == "__main__":
    main()
