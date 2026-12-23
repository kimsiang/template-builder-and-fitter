"""End-to-end checks using only the Python standard library."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

exe = Path(sys.argv[1]).resolve()
base = Path(__file__).resolve().parents[2]
template = base / "data/templates/masterSpline.csv"
root = base / "data/templates/fitTemplate.root"
traces = base / "data/traces"


def run(*args, shape=template, code=0, stdin=""):
    task = subprocess.run([exe, "--template", shape, *args], input=stdin,
                          capture_output=True, text=True, timeout=30)
    if task.returncode != code:
        raise RuntimeError((args, task.returncode, task.stdout, task.stderr))
    if code == 2:
        assert task.stderr and not task.stdout
        return
    result = json.loads(task.stdout)
    assert result["converged"] == (code == 0)
    assert (result["status"] == "ok") == (code == 0)
    return result


pair = traces / "overlap.csv"
r = run(pair, "--diagnostics")
assert len(r["times"]) == 2
assert abs(r["times"][0] - 28.25) < 0.02 and abs(r["times"][1] - 33.65) < 0.02
assert r["ndof"] == 123 and len(r["covariance"]) == 5
assert all(len(row) == 5 for row in r["covariance"])
assert len(r["model"]) == len(r["weighted_residuals"]) == 128
assert math.isclose(sum(x*x for x in r["weighted_residuals"]) / 123, r["reduced_chi2"])
with pair.open() as stream:
    rows = list(csv.DictReader(stream))
for i, row in enumerate(rows):
    assert math.isclose(r["model"][i] + r["weighted_residuals"][i] * float(row["sigma"]),
                        float(row["value"]))
assert run(traces / "negative.csv", "--negative")["scales"][0] < 0
assert run(pair, "--max-pulses", "1")["ndof"] == 125
assert run(pair, "--peak-cutoff", "9999", code=1)["status"] == "below_peak_cutoff"
assert run(pair, "--times", "28,28", code=1)["status"] == "singular_linear_system"
assert run(pair, "--times", "28,34", "--iterations", "1", code=1)["status"] == "iteration_limit"
assert run(traces / "gapped.csv", "--times", "32")["ndof"] == 118

# Check single-column stdin and preservation of a nonzero first sample number.
simple = "value\n" + "\n".join(row["value"] for row in rows)
offset = "time,value\n" + "\n".join(f"{1000+i},{row['value']}" for i, row in enumerate(rows))
for data, start in ((simple, 0), (offset, 1000)):
    s = run("-", "--noise", "1.65", stdin=data)
    assert len(s["times"]) == 2
    assert all(math.isclose(x + start, y) for x, y in zip(r["times"], s["times"]))

run(traces / "gapped.csv", code=2)
run(pair, "--noise", "2", code=2)
run(pair, "--times", "28,", code=2)
run(pair, "--times", "28,34", "--negative", code=2)
run(pair, "--max-pulses", "-1", code=2)
run(pair, "--key", "missing", code=2)
run(pair, "--nonexistent", code=2)
for bad in ("", "0,1\n1,2,3", "0,1\n0,2", "1\n2\n3\nnan", "0,2,-1\n1,3,4"):
    run("-", stdin=bad, code=2)
run(pair, shape=root, code=2)
