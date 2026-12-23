"""The one-file release must run in isolation with no external dependencies."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from pulsefit import TemplateFitter, demo_trace
from tools.single_file import build


class StandaloneTests(unittest.TestCase):
    def test_portable(self):
        with TemporaryDirectory() as folder:
            script = Path(folder) / "pulsefit.py"
            build(script)
            command = [sys.executable, "-S", "-E", "-B"]
            result = subprocess.run(command + ["pulsefit.py", "--demo", "--diagnostics"],
                                    cwd=folder, check=True, capture_output=True, text=True)
            expected = demo_trace().fit(TemplateFitter()).as_dict(diagnostics=True)
            self.assertEqual(json.loads(result.stdout), expected)
            imported = subprocess.run(command + ["-c", "import pulsefit as p; print(p.demo_trace().fit(p.TemplateFitter()).status)"],
                                      cwd=folder, check=True, capture_output=True, text=True)
            self.assertEqual(imported.stdout.strip(), "ok")



    def test_build_and_fit_without_site_packages(self):
        from examples.calibration_data import write_dataset
        with TemporaryDirectory() as folder:
            build(Path(folder) / "pulsefit.py")
            write_dataset(Path(folder) / "data")
            def run(*options):
                p = subprocess.run([sys.executable, "-S", "-E", "-B", "pulsefit.py", *options],
                                   cwd=folder, check=True, capture_output=True, text=True)
                return json.loads(p.stdout)
            summary = run("build", "data/calibration", "--negative", "--clip-min", "-1000",
                          "-o", "learned.csv")
            self.assertEqual(summary["accepted"], 400)
            self.assertEqual(summary["rejected"], {"flat": 1, "clipped": 1, "edge": 1})
            self.assertAlmostEqual(summary["area"], 1)
            pair = run("data/raw/overlap.csv", "--template", "learned.csv", "--negative",
                       "--peak-cutoff", "-100", "--residual-cutoff", "20")
            self.assertEqual(len(pair["times"]), 2)
            self.assertAlmostEqual(max(pair["times"]) - min(pair["times"]), 5.2, delta=0.02)


if __name__ == "__main__":
    unittest.main()
