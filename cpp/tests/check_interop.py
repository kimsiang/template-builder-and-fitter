"""Exchange calibration CSVs between the C++ and Python builders and fitters."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from examples.calibration_data import write_dataset
import pulsefit as pf


def run(*args, reject=False):
    result = subprocess.run(args, capture_output=True, text=True, timeout=60)
    if reject:
        if result.returncode <= 0 or not result.stderr:
            raise AssertionError(f"Expected an input error for {args}, got {result}")
        return
    if result.returncode:
        raise RuntimeError(f"{args} failed with {result.stderr}")
    return json.loads(result.stdout)


def compare(label, actual, expected, tolerance=1e-8):
    for i, (a, b) in enumerate(zip(actual, expected, strict=True)):
        if not math.isclose(a, b, abs_tol=tolerance, rel_tol=tolerance):
            raise AssertionError(f"{label}[{i}] differs: C++ {a}, Python {b}")


def check(folder, builder, fitter):
    write_dataset(folder)
    training = folder / "calibration"
    pair = folder / "raw" / "overlap.csv"
    files = sorted(training.glob("*.csv"))
    py_csv, cpp_csv = folder / "python.csv", folder / "cpp.csv"
    py = pf.TemplateBuilder(negative_polarity=True, clip_min=-1000).build(
        pf.read_waveform(path).value for path in files
    )
    py.save(py_csv)
    build = (builder, training, "--negative", "--clip-min", "-1000", "-o")
    summary = run(*build, cpp_csv)
    for key in ("accepted", "rejected", "phase_counts"):
        if summary[key] != py.summary()[key]:
            raise AssertionError(f"{key}: {summary[key]} != {py.summary()[key]}")
    shape = pf.load_template(cpp_csv)
    compare("grid", (shape.t_min, shape.t_max), (py.template.t_min, py.template.t_max))
    compare("template", shape.values, py.template.values, tolerance=1e-11)

    # Each implementation fits the same held-out pair using the other's CSV.
    cuts = pf.FinderOptions(negative_polarity=True, peak_cutoff=-100,
                            residual_cutoff=20, max_pulses=4)
    fit = pf.read_waveform(pair).fit(pf.TemplateFitter(shape), options=cuts)
    cpp = run(fitter, pair, "--template", py_csv, "--negative", "--peak-cutoff", "-100",
              "--residual-cutoff", "20", "--max-pulses", "4", "--diagnostics")
    if not fit.converged or len(fit.times) != 2 or not cpp["converged"]:
        raise AssertionError("Expected both automatic searches to resolve two pulses")
    compare("times", cpp["times"], fit.times)
    compare("scales", cpp["scales"], fit.scales)
    compare("fit", (cpp["pedestal"], cpp["reduced_chi2"]), (fit.pedestal, fit.chi2))
    compare("model", cpp["model"], fit.model)
    compare("pulls", cpp["weighted_residuals"], fit.residuals)
    for i, row in enumerate(fit.covariance):
        compare(f"covariance row {i}", cpp["covariance"][i], row)

    # A failed rebuild must preserve both the input traces and prior calibration.
    before = files[0].read_bytes(), cpp_csv.read_bytes()
    run(*build, files[0], "--force", reject=True)
    run(*build, cpp_csv, reject=True)
    (training / "bad.csv").write_text("time,value\n0,nan\n", encoding="ascii")
    run(*build, cpp_csv, "--force", reject=True)
    if before != (files[0].read_bytes(), cpp_csv.read_bytes()):
        raise AssertionError("Builder modified a protected input or previous calibration")
    print(f"Matched {py.accepted} training pulses, {len(shape.values)} grid points and two hits.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("builder", type=Path)
    parser.add_argument("fitter", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        check(Path(tmp), args.builder.resolve(), args.fitter.resolve())
