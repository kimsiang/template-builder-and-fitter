"""Invalid inputs should neither inflate efficiency nor destroy a previous run."""
import csv
import gzip
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch

from study.analysis import accepted, interval, summarize, validate_checks
from study.experiment import design
from study.run import write_batches


class StudyIntegrityTests(unittest.TestCase):
    def setUp(self):
        self.good = dict(gap_ns=5.5, ratio=1, noise_adc=1.65, event=0, phase=.1,
                         weak_first=0, clipped=0, n_found=2, status="ok",
                         max_time_err=.3, max_rel_scale_err=.18, gap_err_ns=-.2)
        self.plan = [(5.5, 1., 1.65, 1)]

    def test_counts_and_limits(self):
        for x in [(-1, 10), (0, 0), (11, 10), (2., 10), (True, 1)]:
            with self.subTest(x=x), self.assertRaises(ValueError):
                interval(*x)
        self.assertEqual(interval(1, 1)[1], 1.0)
        self.assertEqual(interval(0, 1)[0], 0.0)

    def test_main_record_consistency(self):
        p, _ = summarize([self.good], plan=self.plan)
        self.assertEqual(p[5.5, 1, 1.65]["separated"], 1)
        self.assertFalse(accepted(dict(self.good, status="no_accepted_fit")))
        for change in (dict(status="no_accepted_fit"), dict(weak_first=1),
                       dict(clipped=2), dict(event=-1), dict(phase=1.0),
                       dict(max_time_err=-.1), dict(gap_err_ns=float("inf")),
                       dict(max_rel_scale_err=float("nan")), dict(n_found=1),
                       dict(max_time_err=""), dict(n_found=-1), dict(n_found=2.4)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                summarize([dict(self.good, **change)], plan=self.plan)
        for events in [[], [self.good, self.good]]:
            with self.assertRaises(ValueError):
                summarize(events, plan=self.plan)

    def test_paired_check(self):
        good = dict(group="uniform", event=0, gap_ns=5.12, before=0, after=1, changed=1)
        plan = [("uniform", 1)]
        self.assertEqual(validate_checks([good], plan)["uniform"], [0, 1, 1])
        for change in (dict(after=2), dict(changed=0), dict(before=1), dict(gap_ns=5),
                       dict(gap_ns=13), dict(event=1), dict(group="other")):
            with self.subTest(change=change), self.assertRaises(ValueError):
                validate_checks([dict(good, **change)], plan)

    def test_seed_aliases_detected(self):
        with patch("study.experiment.GAPS", (5., 5.0001)):
            with self.assertRaisesRegex(ValueError, "distinct"):
                list(design())

    def test_interrupted_and_completed_outputs(self):
        def failed_run():
            yield [self.good]
            raise RuntimeError("interrupted")
        with tempfile.TemporaryDirectory() as td:
            p = Path(td, "events.csv.gz")
            p.write_bytes(b"previous result")
            with self.assertRaises(FileExistsError):
                write_batches(p, [[self.good]])
            with self.assertRaisesRegex(RuntimeError, "interrupted"):
                write_batches(p, failed_run(), force=True)
            self.assertEqual(p.read_bytes(), b"previous result")
            self.assertEqual(list(p.parent.iterdir()), [p])
            self.assertEqual(write_batches(p, [[self.good]], force=True), 1)
            with gzip.open(p, "rt") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(rows[0], {k: str(v) for k, v in self.good.items()})
