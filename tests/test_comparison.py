"""Test event identity, unrounded fit decisions and the archived comparison."""
import csv
import json
import unittest

from study.compare import (HERE, TEMPLATE, digest, paired_checks, paired_counts,
                           read_events)
from study.experiment import CHECKS, design, selection

DATA = HERE / "eigen"


class ComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.meta = json.loads((DATA / "comparison.json").read_text(encoding="utf8"))

    def test_paired_grid(self):
        py, cpp = [read_events(path / "trials.csv.gz") for path in (HERE, DATA)]
        counts = paired_counts(py, cpp)
        with (DATA / "paired.csv").open(newline="", encoding="utf8") as stream:
            saved = list(csv.DictReader(stream))
        self.assertEqual(saved, [{k: str(v) for k, v in r.items()} for r in counts])
        self.assertEqual(len(counts), len(list(design())))
        for row in counts:
            self.assertEqual(row["eigen_count"] - row["python_count"],
                             row["eigen_only"] - row["python_only"])
        self.assertAlmostEqual(self.meta["python_clock"], self.meta["eigen_clock"], places=10)
        self.assertEqual(self.meta["template_sha256"], digest(TEMPLATE))
        self.assertEqual(selection.max_pulses, 4)

    def test_paired_holdout(self):
        py, cpp = [read_events(path / "holdout.csv.gz") for path in (HERE, DATA)]
        checks = paired_checks(py, cpp)
        self.assertEqual(checks, self.meta["validation"])
        self.assertEqual(set(checks), set(dict(CHECKS)))
        cpp[0], cpp[1] = cpp[1], cpp[0]
        with self.assertRaisesRegex(ValueError, "mismatched"):
            paired_checks(py, cpp)

    def test_timing_inputs_and_order(self):
        meta = json.loads((DATA / "timing.json").read_text(encoding="utf8"))
        self.assertEqual(meta["template_sha256"], self.meta["template_sha256"])
        self.assertEqual(meta["build"], self.meta["build"])
        with (DATA / "timing.csv").open(newline="", encoding="utf8") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 2 * meta["rounds"])
        for case, size in [("pairs", 1014), ("singles", 300)]:
            subset = [r for r in rows if r["case"] == case]
            self.assertEqual([int(r["round"]) for r in subset],
                             list(range(1, meta["rounds"] + 1)))
            self.assertEqual({int(row["traces"]) for row in subset}, {size})
            self.assertEqual(len({row["hits"] for row in subset}), 1)
            self.assertEqual([r["first"] for r in subset],
                             ["python", "eigen"] * (meta["rounds"] // 2))
            for row in subset:
                self.assertGreater(min(int(row[k]) for k in ("python_ns", "eigen_ns")), 0)
