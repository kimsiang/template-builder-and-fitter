"""Compare the Python solver to fixed outputs of the original 2016 Eigen fitter."""

import csv
import math
from pathlib import Path
import unittest

from pulsefit import TemplateFitter


HERE = Path(__file__).resolve().parent


class OriginalFitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fitter = TemplateFitter()

    def assert_vector_close(self, label, actual, expected):
        self.assertIsInstance(actual, tuple)
        self.assertEqual(len(actual), len(expected), label)
        for i, (value, target) in enumerate(zip(actual, expected)):
            self.assertTrue(
                math.isclose(value, target, rel_tol=1e-10, abs_tol=1e-10),
                f"{label}[{i}] was {value!r}, original was {target!r}",
            )

    def check_fit(self, case):
        with (HERE.parent / "data" / "traces" / f"{case}.csv").open(
            newline="", encoding="utf-8"
        ) as stream:
            rows = list(csv.DictReader(stream))
        samples = tuple(float(row["time"]) for row in rows)
        trace = tuple(int(row["value"]) for row in rows)
        errors = tuple(float(row["sigma"]) for row in rows)

        reference = (HERE.parent / "data" / "reference" / f"{case}.txt").read_text(encoding="utf-8")
        header, *data = reference.splitlines()
        pulses, count = map(int, header.split())
        seeds, times, scales, summary, *covariance, residuals = (
            tuple(map(float, line.split())) for line in data
        )
        self.assertEqual(len(trace), count)
        self.assertEqual(len(seeds), pulses)
        self.assertEqual(len(covariance), 2 * pulses + 1)
        result = self.fitter.fit(
            trace,
            seeds[0] if pulses == 1 else seeds,
            sigma=errors[0] if len(set(errors)) == 1 else errors,
            sample_times=None if samples == tuple(range(count)) else samples,
        )
        self.assertTrue(result.converged, result.status)
        self.assertEqual(result.ndof, count - 2 * pulses - 1)
        self.assert_vector_close("times", result.times, times)
        self.assert_vector_close("scales", result.scales, scales)
        self.assert_vector_close("pedestal and reduced chi2", (result.pedestal, result.chi2), summary)
        self.assertIsInstance(result.covariance, tuple)
        self.assertEqual(len(result.covariance), len(covariance))
        for i, row in enumerate(covariance):
            self.assert_vector_close(f"covariance[{i}]", result.covariance[i], row)
        self.assert_vector_close("residuals", result.residuals, residuals)
        model = tuple(y - s * r for y, s, r in zip(trace, errors, residuals))
        self.assert_vector_close("model", result.model, model)
        self.assertAlmostEqual(math.fsum(z * z for z in result.residuals) / result.ndof,
                               result.chi2, places=11)

    def test_positive_pulse(self):
        self.check_fit("positive")

    def test_negative_pulse(self):
        self.check_fit("negative")

    def test_overlapping_pulses(self):
        self.check_fit("overlap")

    def test_missing_samples_and_variable_noise(self):
        self.check_fit("gapped")


if __name__ == "__main__":
    unittest.main()
