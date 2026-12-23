"""Independent analytic cases, error handling and numerical safeguards."""

import math
import unittest
from dataclasses import FrozenInstanceError

from pulsefit import Template, TemplateFitter


class SolverTests(unittest.TestCase):
    def setUp(self):
        self.fitter = TemplateFitter(Template([4 - x*x for x in range(-4, 5)], -4, 4))
        self.adc = (6, 9, 13, 13, 4)

    def test_interpolation_and_window(self):
        self.assertEqual(self.fitter.evaluate(0.5), 3.5)
        for t in (-5, -4, 4, 5):
            self.assertEqual(self.fitter.evaluate(t), 0.0)
        self.assertAlmostEqual(self.fitter.evaluate(math.nextafter(4, 0)), -12)
        with self.assertRaises(ValueError):
            self.fitter.evaluate(math.nan)

    def test_reconfigure_fitter(self):
        # Changing grid size or bounds must refresh both derivative tables.
        fitter = TemplateFitter()
        fitter.template = self.fitter.template
        self.assertEqual(fitter.evaluate(0), 4)
        expected = self.fitter.fit(self.adc, 2)
        self.assertEqual(fitter.fit(self.adc, 2), expected)
        with self.assertRaises(TypeError):
            fitter.template = self.adc
        for invalid in (True, None, 10**400, 0, math.inf):
            with self.assertRaises(ValueError):
                fitter.accuracy = invalid
        for invalid in (-1, 0.5, True):
            with self.assertRaises(ValueError):
                fitter.max_iterations = invalid
        self.assertEqual(fitter.fit(self.adc, 2), expected)
        fitter.max_iterations = 0
        self.assertEqual(fitter.fit(self.adc, 2).status, "iteration_limit")

    def test_closed_form(self):
        # The perturbation is orthogonal to the constant, linear and quadratic terms.
        result = self.fitter.fit(self.adc, 2, sigma=2)
        self.assertTrue(result.converged)
        self.assertEqual(result.ndof, 2)
        self.assertAlmostEqual(result.times[0], 2)
        self.assertAlmostEqual(result.scales[0], 2)
        self.assertAlmostEqual(result.pedestal, 5)
        self.assertAlmostEqual(result.reduced_chi2, 1.25)
        self.assertAlmostEqual(result.time_errors[0], math.sqrt(1/40))
        self.assertAlmostEqual(result.scale_errors[0], math.sqrt(2/7))
        for a, b in zip(result.residuals, (0.5, -1, 0, 1, -0.5), strict=True):
            self.assertAlmostEqual(a, b)
        for row, target in zip(result.covariance,
                               ((1/40, 0, 0), (0, 2/7, -4/7), (0, -4/7, 68/35)), strict=True):
            for a, b in zip(row, target, strict=True):
                self.assertAlmostEqual(a, b)
        doubled = self.fitter.fit(self.adc, 2, sigma=1)
        self.assertAlmostEqual(doubled.chi2, result.chi2 * 4)
        self.assertAlmostEqual(doubled.time_errors[0], result.time_errors[0] / 2)
        with self.assertRaises(FrozenInstanceError):
            result.status = "test"

    def test_gaps(self):
        result = self.fitter.fit([5, -1, -1, 5], 10, sample_times=[8, 9, 11, 12],
                                 sigma=(e for e in (1, 2, 3, 4)))
        self.assertTrue(result.converged)
        self.assertAlmostEqual(result.scales[0], -2)
        self.assertAlmostEqual(result.chi2, 0)

    def test_template_units_do_not_set_numerical_rank(self):
        reference = self.fitter.fit(self.adc, 2, sigma=2)
        for multiplier in (1e-16, 1e16):
            shape = Template([v * multiplier for v in self.fitter.template.values], -4, 4)
            fit = TemplateFitter(shape).fit(self.adc, 2, sigma=2)
            self.assertTrue(fit.converged, fit.status)
            self.assertAlmostEqual(fit.times[0], reference.times[0])
            self.assertAlmostEqual(fit.scales[0] * multiplier, reference.scales[0])
            self.assertAlmostEqual(fit.scale_errors[0] * multiplier, reference.scale_errors[0])
            self.assertAlmostEqual(fit.pedestal, reference.pedestal)
            self.assertAlmostEqual(fit.chi2, reference.chi2)

    def test_nearly_coincident_pulses_are_not_resolved(self):
        fitter = TemplateFitter()
        trace = [3 + 200 * fitter.evaluate(i - 30.2) for i in range(80)]
        result = fitter.fit(trace, [30, 30 + 1e-11])
        self.assertFalse(result.converged)
        self.assertEqual(result.covariance, ())

    def test_large_clock_offsets(self):
        fitter = TemplateFitter()
        adc = [10 + 700 * fitter.evaluate(i - 26.2714) for i in range(80)]
        reference = fitter.fit(adc, 26)
        self.assertTrue(reference.converged)
        for origin in (2**42, -2**42):
            shifted = fitter.fit(adc, origin + 26,
                                 sample_times=[origin + i for i in range(len(adc))])
            self.assertTrue(shifted.converged, shifted.status)
            self.assertEqual(shifted.iterations, reference.iterations)
            self.assertEqual(shifted.times[0], origin + reference.times[0])
            self.assertAlmostEqual(shifted.scales[0], reference.scales[0], places=9)
            self.assertAlmostEqual(shifted.chi2, reference.chi2, places=12)

    def test_outlier_does_not_cancel_model(self):
        result = self.fitter.fit([1e18, 11, 13, 11, 5], 2, sigma=[1e18, 1, 1, 1, 1])
        self.assertTrue(result.converged)
        self.assertAlmostEqual(result.pedestal, 5)
        self.assertAlmostEqual(result.model[0], 5)
        self.assertAlmostEqual(result.residuals[0], 1)

    def test_fixed_time(self):
        probe = self.fitter.fit(self.adc, 2, max_iterations=0)
        self.assertFalse(probe.converged)
        self.assertEqual(probe.status, "iteration_limit")
        self.assertEqual(probe.iterations, 1)
        self.assertEqual(probe.covariance, ())
        self.assertAlmostEqual(probe.scales[0], 2)

    def test_saddle(self):
        f = TemplateFitter(Template([math.exp(-0.5*(i/512)**2) for i in range(-4096,4097)], -8, 8))
        pair = [10 + 100*(f.evaluate(i-18) + f.evaluate(i-22)) for i in range(41)]
        self.assertEqual(f.fit(pair, 20).status, "non_minimum")

    def test_singular(self):
        self.assertEqual(self.fitter.fit([1]*8, 2).status, "flat_trace")
        self.assertEqual(self.fitter.fit(range(12), [3, 3]).status, "singular_linear_system")
        self.assertEqual(self.fitter.fit(self.adc, 200).status, "singular_linear_system")
        constant = TemplateFitter(Template((1, 1, 1), -1, 1))
        self.assertEqual(constant.fit(self.adc, 2).status, "singular_time_system")

    def test_invalid(self):
        for seeds in ([], [1, 2], math.nan, math.inf):
            with self.assertRaises(ValueError):
                self.fitter.fit(self.adc, seeds)
        for errors in (0, -1, [1, 2], [1, 2, 0, 4, 5], math.nan, math.inf, 5e-324):
            with self.assertRaises(ValueError):
                self.fitter.fit(self.adc, 2, sigma=errors)
        for x in ([], [0, 1, 2, 2, 4], [1, 0, 2, 3, 4], [0, 1, 2, 3, math.inf]):
            with self.assertRaises(ValueError):
                self.fitter.fit(self.adc, 2, sample_times=x)
        for config in (dict(accuracy=0), dict(accuracy=math.nan),
                       dict(max_iterations=-1), dict(max_iterations=1.1)):
            with self.assertRaises(ValueError):
                TemplateFitter(**config)
