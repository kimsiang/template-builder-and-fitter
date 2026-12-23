"""CSV import, absolute time offsets and fitting of masked samples."""

from dataclasses import replace
from io import StringIO
from pathlib import Path
import unittest

from pulsefit import FinderOptions, TemplateFitter, Waveform, demo_trace, read_waveform


TRACES = Path(__file__).resolve().parents[1] / "examples" / "traces"


class WaveformTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fitter = TemplateFitter()

    def test_embedded_trace_matches_fixture(self):
        waveform = demo_trace()
        self.assertEqual(waveform, read_waveform(TRACES / "overlap.csv"))
        self.assertEqual(len(waveform.value), 128)
        self.assertEqual(waveform.time, tuple(range(128)))
        self.assertEqual(waveform.sigma, (1.65,) * 128)

    def test_value_only(self):
        stream = StringIO(" # comment\n\nvalue\n11\n# ignored\n12.5\n-8\n")
        self.assertEqual(read_waveform(stream), Waveform((0, 1, 2), (11, 12.5, -8), (1, 1, 1)))
        self.assertFalse(stream.closed)
        self.assertEqual(read_waveform(StringIO("11\n12\n"), noise=2.5).sigma, (2.5, 2.5))

    def test_utf8_bom_on_open_stream(self):
        expected = Waveform((0, 1), (10, 20), (1, 1))
        for text in ("value\n10\n20\n", "10\n20\n", "time,value\n0,10\n1,20\n"):
            with self.subTest(text=text):
                self.assertEqual(read_waveform(StringIO("\ufeff" + text)), expected)

    def test_explicit_coordinates_and_uncertainties(self):
        data = StringIO('time, value\n-3, 11\n0.5,"12"\n')
        expected = Waveform((-3, 0.5), (11, 12), (1.25, 1.25))
        self.assertEqual(read_waveform(data, noise=1.25), expected)
        self.assertEqual(read_waveform(StringIO("-3,11,1.25\n0.5,12,1.25\n")), expected)
        stream = StringIO("time,value,sigma\n0,1,1.25\n2,2,3.5\n")
        self.assertEqual(read_waveform(stream), Waveform((0, 2), (1, 2), (1.25, 3.5)))

    def test_absolute_origin_after_search(self):
        waveform = demo_trace()
        offset = 2400.25
        shifted = replace(waveform, time=tuple(t + offset for t in waveform.time))
        relative = waveform.fit(self.fitter)
        absolute = shifted.fit(self.fitter)
        self.assertTrue(absolute.converged)
        self.assertEqual(absolute.times, tuple(t + offset for t in relative.times))
        self.assertEqual(absolute.scales, relative.scales)
        self.assertEqual(absolute.model, relative.model)
        self.assertEqual(absolute.residuals, relative.residuals)
        self.assertEqual(absolute.covariance, relative.covariance)
        seeded = shifted.fit(self.fitter, [offset + 28, offset + 34])
        self.assertTrue(seeded.converged)
        for fitted, expected in zip(seeded.times, absolute.times, strict=True):
            self.assertAlmostEqual(fitted, expected, delta=0.0001)

    def test_freezes_array_inputs_and_expands_scalar_noise(self):
        original = demo_trace()
        mutable = list(original.value)
        wave = Waveform(iter(original.time), mutable, 1.65)
        mutable[28] = -9000
        self.assertEqual(wave, original)
        self.assertEqual(wave.fit(self.fitter), original.fit(self.fitter))
        self.assertEqual(wave.fit(self.fitter, [28, 34]), original.fit(self.fitter, [28, 34]))
        for invalid in (dict(time=(0, 1)), dict(sigma=(1, 2)), dict(sigma=0),
                        dict(value=[float("nan")] * len(wave.value)),
                        dict(time=list(reversed(wave.time)))):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                replace(wave, **invalid)

    def test_large_absolute_sample_counter(self):
        wave = demo_trace()
        # At this origin a float's resolution exceeds the default 1e-4
        # convergence threshold. Time updates still need fractional precision.
        origin = 2**42
        shifted = replace(wave, time=tuple(origin + t for t in wave.time))
        for seeds in (None, (28, 34)):
            with self.subTest(seeds=seeds):
                base = wave.fit(self.fitter, seeds)
                absolute = shifted.fit(self.fitter, None if seeds is None else
                                       tuple(origin + t for t in seeds))
                self.assertTrue(absolute.converged, absolute.status)
                self.assertEqual(absolute.times, tuple(origin + t for t in base.times))
                self.assertEqual(absolute.iterations, base.iterations)
                self.assertEqual(absolute.scales, base.scales)
                self.assertEqual(absolute.residuals, base.residuals)

    def test_gapped_fit_keeps_coordinates(self):
        waveform = read_waveform(TRACES / "gapped.csv")
        with self.assertRaises(ValueError):
            waveform.fit(self.fitter)
        fit = waveform.fit(self.fitter, 32)
        self.assertTrue(fit.converged)
        self.assertAlmostEqual(fit.times[0], 32.3, delta=0.01)
        self.assertEqual(fit.ndof, len(waveform.time) - 3)

    def test_conflicting_search_settings(self):
        waveform = demo_trace()
        with self.assertRaises(ValueError):
            waveform.fit(self.fitter, [28, 34], options=FinderOptions(max_pulses=1))
        with self.assertRaises(ValueError):
            replace(waveform, time=waveform.time[:-1]).fit(self.fitter)

    def test_invalid_csv(self):
        for text in ("", "# no samples", "value\n", "0,1,2,3\n", "1\n2,3\n",
                     "not_a_number\n", "0,nan\n", "inf,1\n", "1,2,inf\n",
                     "0,1,0\n", "0,1,-1\n", "1,2\n1,3\n", "2,1\n1,2\n"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                read_waveform(StringIO(text))
        for noise in (0, -1, float("nan")):
            with self.subTest(noise=noise), self.assertRaises(ValueError):
                read_waveform(StringIO("1\n"), noise=noise)
        with self.assertRaises(ValueError):
            read_waveform(StringIO("0,1,1\n"), noise=2)


if __name__ == "__main__":
    unittest.main()
