"""Check the study design, error accounting and the packaged reference trials."""
import csv
import gzip
from pathlib import Path
import unittest
import pulsefit as pf
from study.analysis import accepted, interval, summarize, validate_checks
from study.experiment import CHECKS, check_trial, clock_offset, design, trial

DATA = Path(__file__).resolve().parents[1] / "study"


class StudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fitter = pf.TemplateFitter.from_file(DATA / "channel00_laser.csv")
        cls.offset = clock_offset(cls.fitter)

    def test_design_and_replay(self):
        self.assertEqual(sum(n for *_, n in design()), 53700)
        self.assertAlmostEqual(self.offset, -0.15507068, places=6)
        for group, k in [("single", 3), ("5.25", 22), ("uniform", 4)]:
            case = check_trial(self.fitter, self.offset, group, k)
            self.assertEqual(case["after"], int(group != "single"))
            if group == "5.25":
                self.assertEqual((case["before"], case["changed"]), (0, 1))
        row = trial(self.fitter, self.offset, 5.25, 1.0, 1.65, 0)
        self.assertTrue(accepted(row))
        self.assertAlmostEqual(row["gap_err_ns"], -0.00142089816, places=6)

    def test_selection(self):
        record = dict(n_found=2, max_time_err=0.5, max_rel_scale_err=0.21)
        self.assertTrue(accepted(record))
        self.assertFalse(accepted(record, tol=0.25))
        self.assertFalse(accepted(record, scale_limit=0.20))
        for n in (0, 1, 3, 4):
            self.assertFalse(accepted(dict(n_found=n)))
        self.assertAlmostEqual(interval(0, 1000)[1], 0.00382675849, places=8)
        self.assertAlmostEqual(interval(200, 200)[1], 1.)

    def test_all_main_events(self):
        with gzip.open(DATA / "trials.csv.gz", "rt", encoding="utf-8") as stream:
            pairs, singles = summarize(csv.DictReader(stream))
        self.assertEqual(len(pairs), 234)
        self.assertEqual([s["split"] for s in singles.values()], [0, 0, 1])
        for filename, table in [("efficiency", pairs), ("false_splits", singles)]:
            with open(DATA / (filename + ".csv"), encoding="utf-8") as stream:
                reader = csv.DictReader(stream)
                for row, actual in zip(reader, table.values(), strict=True):
                    for key, value in actual.items():
                        if value is None:
                            self.assertEqual(row[key], "")
                        else:
                            self.assertAlmostEqual(float(row[key]), value, places=11)
        for row in pairs.values():
            keys = ("no_fit", "one", "wrong_time", "extra", "separated")
            self.assertEqual(sum(row[field] for field in keys), row["trials"])
            self.assertLessEqual(max(row["tight"], row["scale_ok"]), row["separated"])
        nominal = [row for (d, r, s), row in pairs.items() if d > 5 and r == 1 and s == 1.65]
        self.assertEqual(sum(row["trials"] for row in nominal), 3500)
        self.assertEqual(sum(row["separated"] for row in nominal), 3460)
        self.assertEqual(sum(row["one"] for row in nominal), 40)

    def test_independent_events(self):
        with gzip.open(DATA / "holdout.csv.gz", "rt", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        counts = validate_checks(rows, CHECKS)
        self.assertEqual(counts["uniform"], [2993, 3000, 7])
        self.assertEqual(counts["single"], [0, 0, 0])
        self.assertTrue(all(5 < float(row["gap_ns"]) <= 12.5
                            for row in rows if row["group"] == "uniform"))
        self.assertEqual(sum(x[2] for x in counts.values()), 74)


if __name__ == "__main__":
    unittest.main()
