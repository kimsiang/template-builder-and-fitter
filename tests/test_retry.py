"""The optional study retry must be portable and use the original input units."""
from dataclasses import replace
from pathlib import Path
from random import Random
from unittest import TestCase, skipUnless
from importlib.util import find_spec
from unittest.mock import Mock

from pulsefit import FitResult, TemplateFitter, retry_single
from study.experiment import digitize, selection


class RetryTests(TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[1] / "study" / "channel00_laser.csv"
        cls.model = TemplateFitter.from_file(path)
        rng = Random("check-49217-5.25-22")
        cls.adc, *_ = digitize(34+rng.random(), 5.25, 1., 1.65, False, rng)
        cls.single = cls.model.find(cls.adc, sigma=1.65, options=selection)

    def test_both_signs_and_per_sample_weights(self):
        for sign in (-1, 1):
            raw = [sign*y for y in self.adc]
            opts = replace(selection, negative_polarity=sign > 0, peak_cutoff=-100*sign)
            baseline = self.model.find(raw, sigma=1.65, options=opts)
            self.assertEqual(len(baseline.times), 1)
            found = retry_single(self.model, iter(raw), baseline, options=opts,
                                 sigma=iter([1.65] * len(raw)))
            self.assertEqual(len(found.times), 2)
            self.assertLess(found.chi2, 2)
            self.assertAlmostEqual((max(found.times)-min(found.times))*1.25, 5.25, delta=.02)

    @skipUnless(find_spec("numpy"), "optional array support")
    def test_array(self):
        import numpy as np
        result = retry_single(self.model, np.array(self.adc), self.single,
                              sigma=np.full(128, 1.65), options=selection)
        self.assertEqual(len(result.times), 2)

    def test_rank_by_residual_in_adc_not_by_pull(self):
        model = Mock()
        model.fit.return_value = FitResult("non_minimum")
        errors = [1., 3., 1., 1., 1., 1., 1., 1., 1.]
        values = [0., -33., 0., 0., -350., 0., 0., -28., 0.]
        resid = (0., -11., 0., 0., 0., 0., 0., -28., 0.)
        fit = FitResult("ok", times=(4.,), scales=(-1200.,), chi2=100.,
                        residuals=resid, model=tuple(y-e*r for y,e,r in zip(values,errors,resid)))
        self.assertIs(retry_single(model, values, fit, sigma=errors, options=selection), fit)
        self.assertEqual(model.fit.call_args.args[1], (4, 1))

    def test_guards(self):
        for changes in ({"dead_time": 200.}, {"max_pulses": 1}, {"residual_cutoff": 900.}):
            result = retry_single(self.model, self.adc, self.single, sigma=1.65,
                                  options=replace(selection, **changes))
            self.assertIs(result, self.single)
        short = FitResult("ok", times=(2.,), scales=(-1000.,), chi2=200.,
                          model=(0.,)*5, residuals=(0.,)*5)
        self.assertIs(retry_single(self.model, [0]*5, short, options=selection), short)
        for trace, sigma in [(self.adc, 2.0), (self.adc[:-1], 1.65)]:
            with self.assertRaises(ValueError):
                retry_single(self.model, trace, self.single, sigma=sigma, options=selection)
