"""Command-line training tests using temporary synthetic waveform CSVs."""

import contextlib
import io
import json
import math
from pathlib import Path
import tempfile
import unittest

from pulsefit.builder_cli import builder_main
from pulsefit.templates import load_template


class BuilderCommandTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.output = self.folder / "trained.csv"

    def invoke(self, *args, invalid=False):
        output, error = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(output), contextlib.redirect_stderr(error):
            if invalid:
                with self.assertRaises(SystemExit) as exit_info:
                    builder_main(list(map(str, args)))
                self.assertEqual(exit_info.exception.code, 2)
                self.assertEqual(output.getvalue(), "")
                self.assertIn("error:", error.getvalue())
                return error.getvalue()
            self.assertEqual(builder_main(list(map(str, args))), 0)
        self.assertEqual(error.getvalue(), "")
        return json.loads(output.getvalue())

    def write_pulses(self, negative=False):
        # Walk across a full sample period in 60 phases. A small deterministic
        # baseline ripple keeps the noise estimate nonzero.
        files = []
        for i in range(60):
            time = 40.0 + (i + 0.5) / 60
            scale = -500 if negative else 500
            path = self.folder / f"pulse_{i:02d}.csv"
            width = i % 3 + 1
            with path.open("w", encoding="utf-8") as stream:
                print(("value", "time,value", "time,value,sigma")[width - 1], file=stream)
                for sample in range(128):
                    signal = scale * math.exp(-0.5 * ((sample - time) / 1.7) ** 2)
                    adc = round(800 + signal + (sample % 3 - 1))
                    row = (str(adc), f"{sample + 51.5},{adc}", f"{sample + 51.5},{adc},1.0")
                    print(row[width - 1], file=stream)
            files.append(path)
        return files

    def test_directory_repeat_and_overlapping_inputs(self):
        files = self.write_pulses()
        (self.folder / "notes.txt").write_text("ignored", encoding="utf-8")
        first = self.invoke(self.folder, "-o", self.output)
        self.assertEqual(first["accepted"], len(files))
        shape = load_template(self.output)
        self.assertGreater(max(shape.values), 0)
        original = self.output.read_bytes()
        self.assertIn("--force", self.invoke(self.folder, "-o", self.output, invalid=True))
        self.assertEqual(self.output.read_bytes(), original)
        self.assertEqual(first, self.invoke(self.folder, files[0], "-o", self.output, "--force"))
        self.assertEqual(self.output.read_bytes(), original)
        other = self.folder / "second.csv"
        self.assertIn("generated template", self.invoke(self.output, "-o", other, invalid=True))
        self.assertEqual(first, self.invoke(*files, "-o", other))
        self.assertEqual(first, self.invoke(self.folder, "-o", self.output, "--force"))

    def test_negative_and_settings(self):
        self.write_pulses(negative=True)
        summary = self.invoke(
            self.folder, "-o", self.output, "--negative", "--baseline-samples", 12,
            "--pre-samples", 8, "--post-samples", 32, "--phase-bins", 5,
            "--min-snr", 15, "--min-height", 80, "--clip-min", 10, "--clip-max", 1500,
            "--timing", "parabolic",
        )
        self.assertEqual(summary["accepted"], 60)
        self.assertEqual(len(summary["phase_counts"]), 5)
        self.assertEqual(summary["settings"], {
            "negative_polarity": True, "baseline_samples": 12, "pre_samples": 8,
            "post_samples": 32, "phase_bins": 5, "min_snr": 15, "min_height": 80,
            "clip_min": 10, "clip_max": 1500, "timing": "parabolic",
        })
        shape = load_template(self.output)
        self.assertGreater(max(shape.values), 0)

    def test_generated_template_with_leading_comments(self):
        files = self.write_pulses()
        other = self.folder / "previous.csv"
        other.write_text("\ufeff\n# Filtered channel\n# PulseFit template\n"
                         "time,value\n0,0\n0.01,0.1\n", encoding="utf-8")
        summary = self.invoke(self.folder, "-o", self.output)
        self.assertEqual(summary["input_traces"], len(files))
        self.assertIn("generated template", self.invoke(other, "-o", self.output, invalid=True))

    def test_waveforms_are_protected_even_with_force(self):
        source = self.folder / "raw.csv"
        source.write_text("value\n42\n", encoding="utf-8")
        for selected in (source, self.folder):
            error = self.invoke(selected, "--force", "-o", source, invalid=True)
            self.assertIn("overwrite", error)
            self.assertEqual(source.read_bytes(), b"value\n42\n")

    def test_gaps_and_invalid_csv_report_the_filename(self):
        source = self.folder / "bad.csv"
        for rows in ("time,value\n2,3\n4,5\n", "value\n3\nNaN\n", "value\n2,3\n"):
            source.write_text(rows, encoding="utf-8")
            self.assertIn(source.name, self.invoke(source, "-o", self.output, invalid=True))
            self.assertFalse(self.output.exists())

    def test_failed_training_preserves_existing_output(self):
        source = self.folder / "flat.csv"
        source.write_text("value\n" + "5\n" * 128, encoding="utf-8")
        self.output.write_bytes(b"existing template")
        self.assertIn("flat", self.invoke(source, "-o", self.output, "--force", invalid=True))
        self.assertEqual(self.output.read_bytes(), b"existing template")

    def test_usage_and_input_errors(self):
        for args in ((), (self.folder,), (self.folder, "-o", self.output),
                     (self.folder / "missing.csv", "-o", self.output),
                     (self.folder, "-o", self.output, "--timing", "unknown"),
                     (self.folder, "-o", self.output, "--phase-bins", "zero"),
                     (self.folder, "-o", self.folder / "bad.root")):
            with self.subTest(args=args):
                self.invoke(*args, invalid=True)
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
