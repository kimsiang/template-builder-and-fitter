"""Automatic pulse search on known signals from the bundled calibration."""

import unittest
from dataclasses import FrozenInstanceError
from importlib.util import find_spec
from math import inf, nan

from pulsefit import FinderOptions, TemplateFitter, find_pulses


class FinderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fitter = TemplateFitter()
        shape = cls.fitter.evaluate
        times = range(110)
        cls.single = [-1800 + 1000 * shape(i - 32.35) for i in times]
        cls.pair = [cls.single[i] + 240 * shape(i - 16.42) for i in times]
        cls.inverted = [-1450 - (value + 1800) for value in cls.pair]
        cls.close = [cls.single[i] + 750 * shape(i - 35.95) for i in times]
        cls.triple = [cls.pair[i] + 500 * shape(i - 37.45) for i in times]

    def check_pulses(self, result, *truth):
        self.assertTrue(result.converged, result.status)
        self.assertEqual(len(result.times), len(truth))
        self.assertEqual(result.ndof, len(self.single) - 2 * len(truth) - 1)
        for i, (time, scale) in enumerate(truth):
            self.assertAlmostEqual(result.times[i], time, delta=0.002)
            self.assertAlmostEqual(result.scales[i], scale, delta=0.1)

    def test_single(self):
        result = find_pulses(self.fitter, self.single)
        self.check_pulses(result, (32.35, 1000))
        self.assertAlmostEqual(result.pedestal, -1800, delta=0.01)

    def test_secondary_cut_in_adc(self):
        # The residual exceeds 10 ADC but falls below 10 in sigma units.
        result = self.fitter.find(self.pair, sigma=100)
        self.check_pulses(result, (32.35, 1000), (16.42, 240))

    def test_negative_per_sample_errors(self):
        errors = [40 + i % 3 for i in range(len(self.inverted))]
        result = self.fitter.find(self.inverted, sigma=errors,
                                  options=FinderOptions(negative_polarity=True))
        self.check_pulses(result, (32.35, -1000), (16.42, -240))
        self.assertAlmostEqual(result.pedestal, -1450, delta=0.01)

    def test_overlap_and_dead_time(self):
        # The single-pulse time is pulled by >1 sample, triggering a probe.
        self.check_pulses(self.fitter.find(self.close), (32.35, 1000), (35.95, 750))
        result = self.fitter.find(self.close, options=FinderOptions(dead_time=3.75))
        self.assertTrue(result.converged)
        self.assertEqual(len(result.times), 1)

    def test_zero_dead_time_still_seeds_a_distinct_sample(self):
        # A local mismatch leaves the largest residual at the original peak.
        trace = [base + 90 * self.fitter.evaluate(i - 55.2)
                 for i, base in enumerate(self.single)]
        trace[32] += 55
        result = self.fitter.find(trace, options=FinderOptions(dead_time=0, max_pulses=2))
        self.assertTrue(result.converged)
        self.assertEqual(len(result.times), 2)
        self.assertAlmostEqual(result.times[1], 55.2, delta=0.02)

    def test_ratio_cut_applies_only_to_additional_pulses(self):
        # The later pulse lies on the early pulse's tail and is found first.
        trace = [base + 950 * self.fitter.evaluate(i - 35.45)
                 for i, base in enumerate(self.single)]
        options = FinderOptions(ratio_cutoff=1.0)
        result = self.fitter.find(trace, options=options)
        self.check_pulses(result, (35.45, 950), (32.35, 1000))
        self.assertEqual(len(self.fitter.find(self.pair, options=options).times), 1)

    def test_two_pulse_scan(self):
        # Noiseless checks with the bundled pulse shape. The larger scale
        # need not produce the highest raw sample in a strongly merged pair.
        for gap in (3.1, 3.2, 3.4, 3.6, 3.8, 4.0, 4.1, 4.4, 4.6, 5.1, 6.2, 7.3, 9.8):
            for scale in (240, 500, 750, 950):
                with self.subTest(gap=gap, scale=scale):
                    samples = [base + scale * self.fitter.evaluate(i - 32.35 - gap)
                               for i, base in enumerate(self.single)]
                    result = self.fitter.find(samples)
                    self.assertTrue(result.converged, result.status)
                    self.assertEqual(len(result.times), 2)
                    early, late = sorted(zip(result.times, result.scales))
                    self.assertAlmostEqual(early[0], 32.35, delta=0.002)
                    self.assertAlmostEqual(late[0], 32.35 + gap, delta=0.002)
                    self.assertAlmostEqual(early[1], 1000, delta=0.1)
                    self.assertAlmostEqual(late[1], scale, delta=0.1)

    def test_fixed_probe_never_returned_as_accepted_fit(self):
        fitter = TemplateFitter(max_iterations=0)
        result = fitter.find(self.pair)
        self.assertEqual(result.status, "no_accepted_fit")
        self.assertFalse(result.times)
        self.assertEqual(fitter.max_iterations, 0)

    def test_three_in_discovery_order(self):
        self.check_pulses(self.fitter.find(self.triple),
                          (32.35, 1000), (37.45, 500), (16.42, 240))

    def test_veto_preserves_accepted_result(self):
        one = self.fitter.find(self.pair, options=FinderOptions(max_pulses=1))
        self.assertTrue(one.converged)
        self.assertEqual(len(one.times), 1)
        for options in (FinderOptions(ratio_cutoff=0.8), FinderOptions(dead_time=200.5),
                        FinderOptions(residual_cutoff=500)):
            with self.subTest(options=options):
                result = self.fitter.find(self.pair, options=options)
                self.assertEqual(result.times, one.times)
                self.assertEqual(result.residuals, one.residuals)
                self.assertEqual(result.covariance, one.covariance)

    def test_rejections(self):
        cases = [
            ([], {}, "too_few_samples"),
            ([2] * 4, {}, "flat_trace"),
            ([9, 0, 1, 1, 1, 1], {}, "peak_near_edge"),
            ([1, 1, 1, 1, 0, 9], {}, "peak_near_edge"),
            (self.single, dict(peak_cutoff=max(self.single)), "below_peak_cutoff"),
            (self.inverted, dict(negative_polarity=True, peak_cutoff=min(self.inverted)),
             "below_peak_cutoff"),
            (self.pair, dict(scale_cutoff=2000), "no_accepted_fit"),
        ]
        for trace, kwargs, reason in cases:
            with self.subTest(reason=reason):
                result = self.fitter.find(trace, options=FinderOptions(**kwargs))
                self.assertFalse(result.converged)
                self.assertEqual(result.status, reason)
                self.assertFalse(result.times)

    def test_invalid_configuration(self):
        for name, value in (("dead_time", -1), ("max_pulses", 0), ("max_pulses", 1.5),
                            ("peak_cutoff", nan), ("ratio_cutoff", 1.1), ("wiggle_room", 0),
                            ("negative_polarity", "false"), ("scale_cutoff", inf),
                            ("residual_cutoff", -1)):
            with self.subTest(name=name, value=value), self.assertRaises(ValueError):
                FinderOptions(**{name: value})
        options = FinderOptions()
        with self.assertRaises(FrozenInstanceError):
            options.max_pulses = 2

    @unittest.skipUnless(find_spec("numpy"), "optional NumPy arrays")
    def test_numpy_waveforms_and_unsigned_cut(self):
        import numpy as np
        adc = np.rint(1200 - (np.asarray(self.single) + 1800)).astype(np.uint16)
        cfg = FinderOptions(negative_polarity=True, peak_cutoff=np.uint16(1000))
        result = self.fitter.find(adc, options=cfg)
        self.assertTrue(result.converged)
        self.assertAlmostEqual(result.times[0], 32.35, delta=0.01)
        for invalid in (adc[:, None], adc.astype(complex) + 1j):
            with self.assertRaises(ValueError):
                self.fitter.find(invalid)
        with self.assertRaises(ValueError):
            self.fitter.fit(adc, np.asarray([[32]]))
        with self.assertRaises(ValueError):
            self.fitter.fit(adc, 32, sigma=np.full(adc.size, 1 + 1j))

    def test_invalid_data(self):
        for unordered in ({1, 2, 3, 4}, {1: 2, 2: 3, 3: 4, 4: 5}):
            with self.assertRaises(ValueError):
                self.fitter.find(unordered)
        with self.assertRaises(ValueError):
            self.fitter.find([], sigma=-1)
        for sigma in (0, [1], [nan] + [1] * (len(self.single) - 1)):
            with self.assertRaises(ValueError):
                self.fitter.find(self.single, sigma=sigma)
        with self.assertRaises(ValueError):
            self.fitter.find([1, 2, inf, 3])


if __name__ == "__main__":
    unittest.main()
