"""Exercise the installed-style module entry point with site packages disabled."""

import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]
TRACES = ROOT / "data" / "traces"


class CommandLineTests(unittest.TestCase):
    def invoke(self, *arguments, data="", expected=0):
        command = [sys.executable, "-S", "-B", "-E", "-m", "pulsefit", *map(str, arguments)]
        proc = subprocess.run(command, cwd=ROOT, input=data, text=True, capture_output=True,
                              timeout=30)
        self.assertEqual(proc.returncode, expected, proc.stderr or proc.stdout)
        if expected == 2:
            self.assertFalse(proc.stdout)
            self.assertIn("error:", proc.stderr)
            self.assertNotIn("Traceback", proc.stderr)
            return
        result = json.loads(proc.stdout)
        self.assertEqual(result["converged"], expected == 0)
        return result

    def test_demo_equals_csv(self):
        demo = self.invoke("--demo")
        self.assertEqual(demo, self.invoke(TRACES / "overlap.csv"))
        self.assertEqual(demo["status"], "ok")
        self.assertEqual(demo["ndof"], 123)
        self.assertNotIn("weighted_residuals", demo)
        self.assertNotIn("covariance", demo)
        self.assertNotIn("model", demo)
        self.assertAlmostEqual(demo["times"][0], 28.25, delta=0.01)
        self.assertAlmostEqual(demo["times"][1], 33.65, delta=0.01)

    def test_explicit_template_seeds_and_diagnostics(self):
        result = self.invoke("--demo", "--template", ROOT / "data/templates/masterSpline.csv",
                             "--times", "28,34", "--diagnostics")
        self.assertEqual(len(result["covariance"]), 5)
        self.assertTrue(all(len(row) == 5 for row in result["covariance"]))
        with (TRACES / "overlap.csv").open(newline="", encoding="utf-8") as source:
            for row, model, residual in zip(csv.DictReader(source), result["model"],
                                            result["weighted_residuals"], strict=True):
                self.assertAlmostEqual(float(row["value"]), model + residual * float(row["sigma"]))
        chi2 = sum(r * r for r in result["weighted_residuals"]) / result["ndof"]
        self.assertAlmostEqual(chi2, result["reduced_chi2"])

    def test_stdin_with_flat_noise_and_negative_polarity(self):
        path = TRACES / "negative.csv"
        with path.open(newline="", encoding="utf-8") as source:
            samples = "\n".join(row["value"] for row in csv.DictReader(source))
        result = self.invoke("-", "--negative", "--noise", "1.5", data=samples)
        self.assertEqual(result, self.invoke(path, "--negative"))
        self.assertLess(result["scales"][0], 0)
        self.assertAlmostEqual(result["times"][0], 33.7, delta=0.01)

    def test_gapped_waveform_needs_seeds(self):
        path = TRACES / "gapped.csv"
        self.invoke(path, expected=2)
        result = self.invoke(path, "--times", "32")
        self.assertAlmostEqual(result["times"][0], 32.3, delta=0.01)

    def test_negative_absolute_time_guesses(self):
        with (TRACES / "overlap.csv").open(newline="", encoding="utf-8") as source:
            data = "\n".join(f"{int(row['time']) - 40},{row['value']},{row['sigma']}"
                             for row in csv.DictReader(source))
        result = self.invoke("-", "--times", "-12,-6", data=data)
        self.assertAlmostEqual(result["times"][0], 28.25 - 40, delta=0.01)
        self.assertAlmostEqual(result["times"][1], 33.65 - 40, delta=0.01)

    def test_invalid_plot_options_even_for_rejected_waveforms(self):
        with TemporaryDirectory() as folder:
            dest = Path(folder) / "rejected.svg"
            for options in (("--sample-period-ns", "-1"), ("--sample-period-ns", "nan"),
                            ("--window", "30", "10"), ("--window", "150", "180")):
                with self.subTest(options=options):
                    self.invoke("--demo", "--peak-cutoff", "700", "--plot", dest,
                                *options, expected=2)
            self.assertFalse(dest.exists())

    def test_plot_cannot_overwrite_hardlinked_inputs(self):
        with TemporaryDirectory() as folder:
            raw = Path(folder) / "trace.csv"
            raw.write_bytes((TRACES / "overlap.csv").read_bytes())
            alias = Path(folder) / "preview.png"
            try:
                alias.hardlink_to(raw)
            except OSError as exc:
                self.skipTest(f"hard links unavailable: {exc}")
            # Force a rejected waveform so this check runs before Matplotlib.
            self.invoke(raw, "--peak-cutoff", "700", "--plot", alias, expected=2)
            self.assertEqual(raw.read_bytes(), (TRACES / "overlap.csv").read_bytes())

    def test_rejections_and_limits(self):
        capped = self.invoke("--demo", "--max-pulses", "1")
        self.assertEqual(len(capped["times"]), 1)
        rejected = self.invoke("--demo", "--peak-cutoff", "700", expected=1)
        self.assertEqual(rejected["status"], "below_peak_cutoff")
        self.assertNotIn("times", rejected)
        limited = self.invoke("--demo", "--times", "28,34", "--iterations", "1", expected=1)
        self.assertEqual(limited["status"], "iteration_limit")

    def test_usage_errors(self):
        for args in ((), ("--demo", TRACES / "positive.csv"), ("--demo", "--noise", "1"),
                     (TRACES / "overlap.csv", "--noise", "1"), ("--demo", "--iterations", "0"),
                     ("--demo", "--times", "28,34", "--negative"), ("--demo", "--key", "x"),
                     ("--demo", "--times", "28,"), ("--demo", "--dead-time", "-1"),
                     ("--demo", "--sample-period-ns", "1.25"), ("--demo", "--window", "20", "40"),
                     ("--demo", "--template", ""), ("--demo", "--plot", ""),
                     ("--demo", "--template", ROOT / "data/templates/fitTemplate.root")):
            with self.subTest(args=args):
                self.invoke(*args, expected=2)
        self.invoke("-", data="value\n1\n2,3\n", expected=2)


if __name__ == "__main__":
    unittest.main()
