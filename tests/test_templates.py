"""Template input tests. Run with python -m unittest tests.test_templates."""

import math
import sys
import unittest
from dataclasses import FrozenInstanceError
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from pulsefit.templates import Template, load_template

ROOT_FILE = Path(__file__).resolve().parents[1] / "data" / "templates" / "fitTemplate.root"


class TemplateTests(unittest.TestCase):
    def test_unordered_values_rejected(self):
        for values in ({1, 2}, {1: 2, 2: 3}):
            with self.subTest(values=values), self.assertRaises(ValueError):
                Template(values, -1, 1)

    @unittest.skipUnless(find_spec("numpy"), "optional NumPy arrays")
    def test_only_real_1d_arrays(self):
        import numpy as np
        self.assertEqual(Template(np.array([0, 1, 0]), -1, 1).values, (0., 1., 0.))
        for values in (np.array([[0], [1]]), np.array([0, 1+1j])):
            with self.subTest(values=values), self.assertRaises(ValueError):
                Template(values, -1, 1)
        with self.assertRaises(ValueError):
            Template([0, 1, 0], np.complex128(1+1j), 2)

    def test_immutable_numeric_copy(self):
        input_values = [0, 9, -3]
        shape = Template(input_values, -1, 1)
        input_values[1] = 0
        self.assertEqual(shape.values, (0., 9., -3.))
        self.assertTrue(all(isinstance(x, float) for x in shape.values))
        with self.assertRaises(FrozenInstanceError):
            shape.t_min = 0

    def test_invalid_template(self):
        for args in (
            ([], -1, 1), ([1], -1, 1), ("123", -1, 1), ([0, "bad"], 0, 1),
            ([math.inf, 3], -1, 1), ([0, math.nan], -1, 1), ([0, 1], 2, 2),
            ([0, 1], 1, -1), ([0, 1], math.nan, 1), ([0, 1], 0, math.inf),
            ([0, 1], -1e308, 1e308), ([0, 1], 0, 5e-324),
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                Template(*args)

    def test_bundled_grid(self):
        # Independent values from fPoly in the supplied fitTemplate.root.
        t = load_template()
        self.assertEqual((t.t_min, t.t_max, len(t.values)), (-20.5, 79.4, 50000))
        for i, expected in (
            (0, 1.2886721741519451e-05),
            (10000, 0.31124388415004245),
            (10260, 0.3233531251360886),
            (20000, -0.012318077357044797),
            (49999, 6.467644469473333e-06),
        ):
            self.assertAlmostEqual(t.values[i], expected, delta=1e-14)

    def test_compact_json_comment(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "cpp.csv"
            path.write_text('# {"accepted":2,"counts":[1,1]}\ntime,value\n0,0\n1,1\n')
            self.assertEqual(load_template(path), Template((0, 1), 0, 1))

    def test_uniform_csv(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "sampled.csv"
            path.write_text("# grid\ntime,value\n -0.1, 1.2\n0,2\n\n0.1, 3.4\n", encoding="utf-8")
            self.assertEqual(load_template(str(path), points=12), Template((1.2, 2, 3.4), -0.1, 0.1))
            path.write_text("0,2\n1,4", encoding="utf-8")
            self.assertEqual(load_template(path).values, (2, 4))

    def test_nonuniform_knots_and_last_interval(self):
        # x^3 on [0,1] and [1,3]. Coefficients at the final knot are unused.
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "knots.csv"
            data = "0,0,0,0,1\n1,1,3,3,1\n3,27,0,0,0\n"
            path.write_text(data, encoding="utf-8")
            t = load_template(path, points=7)
            self.assertEqual(t.values, (0, 0.125, 1, 3.375, 8, 15.625, 27))
            for bad in (0, 1, 3.5):
                with self.subTest(points=bad), self.assertRaisesRegex(ValueError, "points"):
                    load_template(path, points=bad)

    def test_large_time_origin_does_not_hide_gaps(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "offset.csv"
            t = 10**15
            path.write_text(f"{t},0\n{t+1},1\n{t+2},0\n", encoding="ascii")
            self.assertEqual(load_template(path).values, (0., 1., 0.))
            path.write_text(f"{t},0\n{t+1},1\n{t+3},0\n", encoding="ascii")
            with self.assertRaisesRegex(ValueError, "evenly spaced"):
                load_template(path)
            path.write_text(f"{t},0,1,0,0\n{t+1},1,0,0,0\n", encoding="ascii")
            for points in (11, 100):
                with self.assertRaisesRegex(ValueError, "spacing"):
                    load_template(path, points=points)

    def test_reject_invalid_csv(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "invalid.csv"
            with self.assertRaises(FileNotFoundError):
                load_template(path)
            for data in (
                "", "x,y,b,c,d\n", "0,1\n", "0,1\n0,2", "0,1\n-1,2",
                "0,1\n1,2\n3,3", "0,1\n1,2,3", "0,1\n1,nan", "0,1\n1,2!",
                "0,1\n1,", '0,1\n1,"2', "0,1,2\n1,2,3", "x,y,b,c,d\n0,0,0,0,1\n1,1,3,3",
                "0,0,0,0,1e308\n2,1,2,3,4",
            ):
                path.write_text(data, encoding="utf-8")
                with self.subTest(data=data), self.assertRaisesRegex(ValueError, "invalid.csv"):
                    load_template(path)

    def test_without_uproot(self):
        with patch.dict(sys.modules, {"uproot": None}):
            self.assertEqual(len(load_template(points=5).values), 5)
            with self.assertRaisesRegex(ImportError, "install uproot"):
                load_template(ROOT_FILE)

    @unittest.skipUnless(find_spec("uproot"), "optional uproot package unavailable")
    def test_root_equivalence_and_key_selection(self):
        import uproot

        self.assertEqual(load_template(ROOT_FILE), load_template())
        other = load_template(ROOT_FILE, key="realTimeSpline", points=25)
        self.assertEqual((other.t_min, other.t_max, len(other.values)), (0.002, 1.0, 25))
        with self.assertRaisesRegex(ValueError, "TSpline3"):
            load_template(ROOT_FILE, key="ptimes")
        with self.assertRaisesRegex(ValueError, "no object"):
            load_template(ROOT_FILE, key="absent")
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "directory.root"
            with uproot.recreate(path) as root:
                root.mkdir("calibration")
            with self.assertRaisesRegex(ValueError, "TSpline3"):
                load_template(path, key="calibration")


if __name__ == "__main__":
    unittest.main()
