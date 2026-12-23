"""Replay the reference digitizer streams in the standalone C++/Eigen finder."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

import pulsefit as pf
from . import experiment as ex
from .analysis import accepted, summarize, validate_checks

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE / "channel00_laser.csv"


def write_traces(work):
    """Keep truth in the driver. Only scalar sigma and 128 ADC samples go to C++."""
    truth, checks, clock = [], [], []
    with (work / "clock.txt").open("w", encoding="ascii") as out:
        for i in range(64):
            t = 34 + (i + 0.5) / 64
            adc, *_ = ex.digitize(t, 0, 0, 0, False, Random(i))
            print(1.65, *adc, file=out)
            clock.append(t)
    with (work / "main.txt").open("w", encoding="ascii") as out:
        for gap, ratio, noise, n in ex.design():
            for k in range(n):
                early, (adc, times, sizes, clip) = ex.injection(gap, ratio, noise, k)
                truth.append((gap, ratio, noise, k, early, times, sizes, clip))
                print(noise, *adc, file=out)
    with (work / "checks.txt").open("w", encoding="ascii") as out:
        for group, n in ex.CHECKS:
            for k in range(n):
                gap, noise, adc, t = ex.check_injection(group, k)
                checks.append((group, k, gap, t))
                print(noise, *adc, file=out)
    return clock, truth, checks


def run_native(exe, work, name, retry=False):
    output = work / (name + ("-retry.csv" if retry else ".csv"))
    command = [exe, TEMPLATE, work / (name + ".txt"), output]
    subprocess.run(command + (["--retry"] if retry else []), check=True)
    with output.open(encoding="ascii", newline="") as stream:
        for row in csv.DictReader(stream):
            n = int(row["n_found"])
            if not 0 <= n <= ex.selection.max_pulses or (n > 0) != (row["status"] == "ok"):
                raise ValueError("invalid native pulse count or status")
            times = tuple(float(row[f"t{i}"]) for i in range(n))
            scales = tuple(float(row[f"s{i}"]) for i in range(n))
            chi = float(row["chi2"]) if n else None
            if n and (not all(map(math.isfinite, (*times, *scales, chi))) or chi < 0):
                raise ValueError("nonfinite native result")
            if row["changed"] not in ("0", "1") or (row["changed"] == "1" and not retry):
                raise ValueError("invalid native retry flag")
            yield pf.FitResult(row["status"], times, scales, chi2=chi), row["changed"] == "1"


def read_events(path):
    with gzip.open(path, "rt", encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def write_records(path, rows):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "xt", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reconstruct(exe, work, inputs):
    clock, truth, checks = inputs
    offsets = []
    for t, (fit, _) in zip(clock, run_native(exe, work, "clock"), strict=True):
        if not fit.converged or len(fit.times) != 1:
            raise ValueError("C++ failed the isolated clock calibration")
        offsets.append(fit.times[0] - t)
    offset = sum(offsets) / len(offsets)
    trials = [ex.score_trial(fit, offset, *meta) for meta, (fit, _) in
              zip(truth, run_native(exe, work, "main"), strict=True)]
    holdout = []
    for meta, (base, _), (alt, changed) in zip(
            checks, run_native(exe, work, "checks"),
            run_native(exe, work, "checks", retry=True), strict=True):
        if not changed and base != alt:
            raise ValueError("fit changed without retry flag")
        holdout.append(ex.score_check(base, alt if changed else base, offset, *meta))
    return trials, holdout, offset


def paired_counts(reference, native):
    """Validate order and denominators before tabulating paired disagreements."""
    summary = []
    py, single_py = summarize(reference)
    cpp, single_cpp = summarize(native)
    fields = ("gap_ns", "ratio", "noise_adc", "event", "phase", "weak_first", "clipped")
    rows = defaultdict(list)
    for a, b in zip(reference, native, strict=True):
        key = tuple(float(a[k]) for k in fields)
        if key != tuple(float(b[k]) for k in fields):
            raise ValueError("mismatched trial IDs or injections")
        rows[key[:3]].append((a, b))
    for key, group in rows.items():
        gap, ratio, noise = key
        kind = "pair" if ratio else "single"
        if ratio:
            left, right = py[key]["separated"], cpp[key]["separated"]
        else:
            left, right = single_py[noise]["split"], single_cpp[noise]["split"]
        def decision(row):
            return accepted(row) if ratio else int(row["n_found"]) >= 2
        flags = [(decision(a), decision(b)) for a, b in group]
        summary.append(dict(
            kind=kind, gap_ns=gap, ratio=ratio, noise_adc=noise, trials=len(group),
            python_count=left, eigen_count=right, python_only=sum(a and not b for a, b in flags),
            eigen_only=sum(b and not a for a, b in flags),
            multiplicity_diff=sum(int(a["n_found"]) != int(b["n_found"]) for a, b in group),
            status_diff=sum(a["status"] != b["status"] for a, b in group)))
    return summary


def paired_checks(reference, native):
    result = {}
    py, cpp = (validate_checks(records, ex.CHECKS) for records in (reference, native))
    for group, n in ex.CHECKS:
        result[group] = dict(trials=n, python=py[group], eigen=cpp[group], mismatched=0)
    for a, b in zip(reference, native, strict=True):
        if (a["group"] != b["group"] or int(a["event"]) != int(b["event"])
                or float(a["gap_ns"]) != float(b["gap_ns"])):
            raise ValueError("mismatched validation events")
        if any(int(a[k]) != int(b[k]) for k in ("before", "after", "changed")):
            result[a["group"]]["mismatched"] += 1
    return result


def native_version(exe):
    version = subprocess.check_output([exe, "--version"], text=True).strip()
    if " | Eigen " not in version or not version.endswith(" | Release"):
        raise ValueError("use a Release build with Eigen enabled")
    return version


def save_comparison(exe, work, output, inputs):
    version = native_version(exe)
    python_clock = ex.clock_offset(pf.TemplateFitter.from_file(TEMPLATE))
    trials, checks, native_clock = reconstruct(exe, work, inputs)
    paired = paired_counts(read_events(HERE / "trials.csv.gz"), trials)
    validation = paired_checks(read_events(HERE / "holdout.csv.gz"), checks)
    metadata = dict(build=version, python_clock=python_clock, eigen_clock=native_clock,
                    template_sha256=digest(TEMPLATE), validation=validation,
                    adc_sha256={s: digest(work / (s + ".txt")) for s in ("main", "clock", "checks")})
    output.mkdir(parents=True, exist_ok=False)
    write_records(output / "trials.csv.gz", trials)
    write_records(output / "holdout.csv.gz", checks)
    write_records(output / "paired.csv", paired)
    (output / "comparison.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf8")
    print(version)
    print(f"{len(trials)} grid and control events, {len(checks)} validation events")
    for name in ("python_only", "eigen_only", "multiplicity_diff", "status_diff"):
        print(name, sum(r[name] for r in paired))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path, help="path to Release pulsefit_replay")
    parser.add_argument("output", type=Path, help="new directory for the paired comparison")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("choose a new output directory")
    exe = args.replay.resolve()
    native_version(exe)
    with TemporaryDirectory() as folder:
        work = Path(folder)
        save_comparison(exe, work, args.output, write_traces(work))


if __name__ == "__main__":
    main()
