"""Paired single-worker timing on preloaded traces from the pileup study."""
import argparse
import json
import os
from pathlib import Path
import platform
from random import Random
import statistics
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns

import pulsefit as pf
from . import experiment as ex
from .compare import TEMPLATE, digest, native_version, write_records


def workloads():
    # Preserve the relative sizes of all grid cells. Use a larger control
    # fraction because isolated traces take much less time to fit.
    cases = {"pairs": [], "singles": []}
    for gap, ratio, noise, count in ex.design():
        case, step = ("pairs", 50) if ratio else ("singles", 10)
        for k in range(0, count, step):
            _, (adc, *_) = ex.injection(gap, ratio, noise, k)
            cases[case].append((noise, list(map(float, adc))))
    for data in cases.values():
        Random(29486).shuffle(data)
    return cases


def python_time(model, batch):
    for sigma, adc in batch[:32]:
        model.find(adc, sigma=sigma, options=ex.selection)
    hits = 0
    start = perf_counter_ns()
    for sigma, adc in batch:
        fit = model.find(adc, sigma=sigma, options=ex.selection)
        if fit.converged:
            hits += len(fit.times)
    return perf_counter_ns() - start, hits


def eigen_time(exe, path):
    record = subprocess.check_output([exe, TEMPLATE, path, "--time"], text=True)
    elapsed, hits = map(int, record.split(","))
    return elapsed, hits


def paired_rounds(exe, folder, batches, rounds):
    model = pf.TemplateFitter.from_file(TEMPLATE)
    counts = {}
    for r in range(1, rounds + 1):
        for case, batch in batches.items():
            runs = {}
            order = ("python", "eigen") if r % 2 else ("eigen", "python")
            for name in order:
                elapsed, hits = (python_time(model, batch) if name == "python" else
                                 eigen_time(exe, folder / (case + ".txt")))
                if elapsed <= 0 or hits <= 0 or counts.setdefault(case, hits) != hits:
                    raise ValueError(f"timing or hit count mismatch for {case}")
                runs[name] = elapsed
            print(f"{case} round {r}   {runs['python']/runs['eigen']:.2f}x", flush=True)
            yield dict(case=case, round=r, first=order[0], traces=len(batch), hits=hits,
                       python_ns=runs["python"], eigen_ns=runs["eigen"])


def cpu_name():
    path = Path("/proc/cpuinfo")
    if path.is_file():
        for line in path.read_text().splitlines():
            if line.startswith("model name"):
                return line.partition(":")[2].strip()
    return platform.processor() or platform.machine()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path, help="Release pulsefit_replay executable")
    parser.add_argument("output", type=Path, help="folder for new timing.csv and timing.json")
    parser.add_argument("--rounds", type=int, default=8)
    parser.add_argument("--cpu", type=int, help="bind driver and child to one allowed Linux CPU")
    args = parser.parse_args()
    if args.rounds < 2 or args.rounds % 2:
        parser.error("use a positive even number of rounds")
    if args.cpu is not None:
        if not hasattr(os, "sched_setaffinity") or args.cpu not in os.sched_getaffinity(0):
            parser.error("choose an allowed CPU on Linux, or omit --cpu")
        os.sched_setaffinity(0, {args.cpu})
    exe = args.replay.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    table, info = (args.output / ("timing." + ext) for ext in ("csv", "json"))
    if table.exists() or info.exists():
        parser.error("choose a folder without existing timing results")
    metadata = dict(cpu=cpu_name(), system=platform.system(), machine=platform.machine(),
                    affinity=args.cpu, python=platform.python_implementation() + " " + sys.version.split()[0],
                    build=native_version(exe), template_sha256=digest(TEMPLATE), rounds=args.rounds,
                    warmup=32, adc_sha256={})
    with TemporaryDirectory() as temp:
        work = Path(temp)
        batches = workloads()
        for name, series in batches.items():
            path = work / (name + ".txt")
            with path.open("w", encoding="ascii") as stream:
                for noise, adc in series:
                    print(noise, *adc, file=stream)
            metadata["adc_sha256"][name] = digest(path)
        records = list(paired_rounds(exe, work, batches, args.rounds))
    write_records(table, records)
    with info.open("x", encoding="utf8") as out:
        out.write(json.dumps(metadata, indent=2) + "\n")
    for case in batches:
        ratios = [row["python_ns"]/row["eigen_ns"] for row in records if row["case"] == case]
        print(f"{case} median paired speedup {statistics.median(ratios):.2f}x")


if __name__ == "__main__":
    main()
