"""Optional integration test for the original builder. Requires PyROOT and NumPy."""

import argparse
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import ROOT


def write_traces(path):
    """Make a synthetic example of the hard-coded detector tree and branch."""
    rng = np.random.default_rng(10475)
    with ROOT.TFile(str(path), "RECREATE") as output:
        output.mkdir("testPulseAnalyzer").mkdir("pulseAnalyzer").cd()
        tree = ROOT.TTree("calo0", "Synthetic positive pulses")
        trace = ROOT.std.vector("short")()
        tree.Branch("xtal31Trace", trace)
        x = np.arange(192)
        for _ in range(6000):
            t = x - rng.uniform(74.5, 75.5)
            width = np.where(t > 0, 3.2, 1.6)
            signal = rng.uniform(1150, 1650) * np.exp(-0.5 * (t / width)**2)
            trace.clear()
            trace += np.rint(rng.normal(117, 5, len(t)) + signal).astype(np.int16)
            tree.Fill()
        tree.Write()


def check(builder):
    # The archived program always recreates templateFile.root in its working directory.
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        write_traces(work / "traces.root")
        subprocess.run([builder.resolve(), "traces.root"], cwd=work, check=True)
        with ROOT.TFile(str(work / "templateFile.root"), "READ") as result:
            shape = result.Get("masterSpline")
            if not shape or not shape.InheritsFrom("TSpline3") or shape.GetNp() != 100:
                raise RuntimeError("Expected a 100-knot masterSpline from the archived builder")
            knots = np.linspace(shape.GetXmin(), shape.GetXmax(), shape.GetNp())
            values = [shape.Eval(float(x)) for x in knots]
            if not all(map(math.isfinite, values)) or max(values) < 0.05:
                raise RuntimeError("Unexpected or nonfinite pulse shape")
            if not 8 <= values.index(max(values)) <= 12:
                raise RuntimeError("Peak outside the expected alignment window")
            print("Passed on 6,000 simulated traces with a 100-knot output spline.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("builder", type=Path, help="Path to the original_builder executable")
    check(parser.parse_args().builder)
