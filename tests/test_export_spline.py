"""Keep the portable calibration reproducible with the optional Python file reader."""
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from tools.export_spline import export_spline

REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO / "data/templates/fitTemplate.root"


class SplineExportTests(unittest.TestCase):
    def test_input_is_protected_before_opening(self):
        with TemporaryDirectory() as tmp:
            source = Path(tmp) / "waveform.csv"
            source.write_bytes(b"sample\n")
            with self.assertRaises(ValueError):
                export_spline(source, source, force=True)
            self.assertEqual(source.read_bytes(), b"sample\n")
            with self.assertRaises(ValueError):
                export_spline(source, Path(tmp) / "wrong.root")

    @unittest.skipUnless(find_spec("uproot"), "optional uproot package unavailable")
    def test_reproduce_coefficients(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "master.csv"
            self.assertEqual(export_spline(SOURCE, out), 1000)
            expected = (REPO / "data/templates/masterSpline.csv").read_bytes()
            self.assertEqual(out.read_bytes(), expected)
            with self.assertRaises(FileExistsError):
                export_spline(SOURCE, out)
            with self.assertRaises(ValueError):
                export_spline(SOURCE, out, key="masterGraph", force=True)
            self.assertEqual(out.read_bytes(), expected)
