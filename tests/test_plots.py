"""Publication plots must reproduce the numerical fit without double counting B."""

import importlib.util
import math
import unittest

from pulsefit import TemplateFitter, demo_trace, plot_fit


@unittest.skipUnless(importlib.util.find_spec("matplotlib"), "optional Matplotlib unavailable")
class PlotTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import matplotlib
        matplotlib.use("Agg")
        cls.fitter = TemplateFitter()
        cls.wave = demo_trace()
        cls.fit = cls.wave.fit(cls.fitter, [34, 28])

    def tearDown(self):
        import matplotlib.pyplot as plt
        plt.close("all")

    def test_order_time_conversion_and_pedestal(self):
        ax = plot_fit(self.fitter, self.wave, self.fit, sample_period_ns=1.25, window=(15, 50))
        data, total, first, last = ax.lines
        self.assertEqual(ax.get_xlabel(), "Time [ns]")
        self.assertEqual(tuple(data.get_xdata()), tuple(t*1.25 for t in range(15, 51)))
        self.assertGreater(self.fit.times[0], self.fit.times[1])
        self.assertNotEqual(first.get_color(), last.get_color())
        self.assertIn("ns", ax.texts[0].get_text())
        for t, y, a, b in zip(total.get_xdata(), total.get_ydata(), first.get_ydata(), last.get_ydata()):
            expected = self.fit.pedestal + self.fit.scales[1] * self.fitter.evaluate(t/1.25-self.fit.times[1])
            self.assertAlmostEqual(a, expected, places=8)
            self.assertAlmostEqual(y, a + b - self.fit.pedestal, places=8)

    def test_samples_and_invalid_windows(self):
        ax = plot_fit(self.fitter, self.wave, self.fit)
        self.assertEqual(ax.get_xlabel(), "Sample number")
        self.assertEqual(ax.texts[0].get_text(), "Δt = 5.4 samples")
        for kwargs in (dict(window=(2, 1)), dict(window=(200, 250)), dict(sample_period_ns=0),
                       dict(sample_period_ns=math.inf)):
            with self.assertRaises(ValueError):
                plot_fit(self.fitter, self.wave, self.fit, **kwargs)


if __name__ == "__main__":
    unittest.main()
