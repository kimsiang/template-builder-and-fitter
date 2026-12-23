"""Publication plots must reproduce the numerical fit without double counting B."""

from contextlib import redirect_stdout
from dataclasses import replace
import importlib.util
from io import StringIO
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from pulsefit import TemplateFitter, Waveform, demo_trace, plot_fit
from pulsefit.cli import main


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

    def test_absolute_offset_and_plot_only_time_conversion(self):
        origin = 100_000_000.25
        shifted = replace(self.wave, time=tuple(origin + t for t in self.wave.time))
        fit = shifted.fit(self.fitter)
        window = (origin + 15, origin + 50)
        ax = plot_fit(self.fitter, shifted, fit, sample_period_ns=1.25, window=window)
        self.assertEqual(tuple(ax.get_xlim()), tuple(t * 1.25 for t in window))
        self.assertEqual(ax.texts[0].get_text(), "Δt = 6.7 ns")
        ax.figure.canvas.draw()
        renderer = ax.figure.canvas.get_renderer()
        offset = ax.xaxis.get_offset_text().get_window_extent(renderer)
        label = ax.xaxis.label.get_window_extent(renderer)
        self.assertFalse(offset.overlaps(label))
        tx, y = ax.lines[1].get_data()
        self.assertAlmostEqual(tx[y.argmax()], 1.25 * (origin + 28.25), delta=0.25)

    def test_plot_cli_keeps_json_in_samples_and_releases_figure(self):
        import matplotlib.pyplot as plt
        previous = plt.get_fignums()
        with TemporaryDirectory() as directory, redirect_stdout(StringIO()) as output:
            path = Path(directory) / "fit.svg"
            self.assertEqual(main(["--demo", "--plot", str(path), "--sample-period-ns", "1.25"]), 0)
            self.assertIn("<svg", path.read_text(encoding="utf-8"))
        self.assertEqual(json.loads(output.getvalue()), self.wave.fit(self.fitter).as_dict())
        self.assertEqual(previous, plt.get_fignums())

    def test_gaps_do_not_hide_fitted_pulses(self):
        # A uniform 50k-point grid across this range would entirely miss both pulses.
        sparse = Waveform((*self.wave.time, 10_000_000), (*self.wave.value, 125), 1.65)
        fit = sparse.fit(self.fitter, [28, 34])
        self.assertTrue(fit.converged)
        model = plot_fit(self.fitter, sparse, fit).lines[1].get_ydata()
        self.assertGreaterEqual(max(model), max(fit.model) - 0.2)
        self.assertAlmostEqual(model[-1], fit.pedestal)
        # A subset in the same coordinate frame is also valid for overlay.
        subset = Waveform(sparse.time[:51], sparse.value[:51], sparse.sigma[:51])
        ax = plot_fit(self.fitter, subset, fit)
        self.assertEqual(tuple(ax.lines[0].get_ydata()), subset.value)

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
