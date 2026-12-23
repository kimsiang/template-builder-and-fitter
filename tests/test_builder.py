"""Check learned templates on analytic pulses independent of the supplied spline."""

import itertools
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from pulsefit import TemplateBuilder, TemplateFitter


WIDTH = 1.6
N_SAMPLES = 144
N_TRAIN = 240


def gaussian(t):
    """Unit-area Gaussian in sample coordinates."""
    return math.exp(-0.5 * (t / WIDTH)**2) / (math.sqrt(2 * math.pi) * WIDTH)


def trace(time, area, pedestal=900):
    return [pedestal + area * gaussian(i - time) for i in range(N_SAMPLES)]


def training(sign=1):
    # Uniform offsets between integer sample centers, with independently
    # varying pedestal, pulse area and peak index. Only one pass is possible.
    for i in range(N_TRAIN):
        phase = (i + 0.5) / N_TRAIN - 0.5
        yield trace(40 + i % 7 + phase, sign * (1200 + 40 * (i % 13)), 880 + i % 17)


class BuilderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.positive = TemplateBuilder().build(training())
        cls.negative = TemplateBuilder(negative_polarity=True).build(training(-1))

    def check_shape(self, build):
        shape = build.template
        y = shape.values
        step = (shape.t_max - shape.t_min) / (len(y) - 1)
        area = step * math.fsum((a + b) * 0.5 for a, b in zip(y, y[1:]))
        self.assertAlmostEqual(area, 1.0, places=10)
        self.assertAlmostEqual(build.area, area, places=12)
        self.assertEqual((y[0], y[-1]), (0, 0))
        self.assertAlmostEqual(shape.t_min + y.index(max(y)) * step, 0, delta=0.1)
        self.assertGreater(max(y), 0)
        fitted_shape = TemplateFitter(shape)
        for t in (-2 * WIDTH, -WIDTH, 0.0, WIDTH, 2 * WIDTH):
            self.assertAlmostEqual(fitted_shape.evaluate(t), gaussian(t), delta=0.005)

    def test_cdf_and_polarity(self):
        for build in (self.positive, self.negative):
            self.assertEqual(build.accepted, N_TRAIN)
            self.assertEqual(sum(build.rejected.values()), 0)
            self.assertIsInstance(build.phase_counts, tuple)
            self.assertEqual(len(build.phase_counts), 10)
            self.assertEqual(build.phase_counts, (N_TRAIN // 10,) * 10)
            self.assertEqual(sum(build.phase_counts), N_TRAIN)
            self.check_shape(build)
            summary = json.loads(json.dumps(build.summary(), allow_nan=False))
            self.assertEqual(summary["accepted"], N_TRAIN)

    def test_phase_profiles_recover_interleaved_knots(self):
        built = self.negative
        self.assertEqual(len(built.phase_profiles), 10)
        self.assertGreater(built.normalization, 0)
        model = TemplateFitter(built.template)
        for index, profile in enumerate(built.phase_profiles):
            self.assertEqual(profile.bin_index, index)
            self.assertEqual(profile.count, built.phase_counts[index])
            self.assertAlmostEqual(profile.phase, (index + 0.5) / 10 - 0.5)
            self.assertEqual(len(profile.values), 81)
            # Uniform phases place the central knots exactly on the 0.01 grid.
            for lag in range(-5, 6):
                x = lag - profile.phase - built.peak_offset
                expected = profile.values[lag + built.settings.pre_samples] / built.normalization
                self.assertAlmostEqual(model.evaluate(x), expected, places=11)

    def test_parabolic_alignment(self):
        build = TemplateBuilder(timing="parabolic", phase_bins=8).build(training())
        self.assertEqual(build.accepted, N_TRAIN)
        self.assertEqual(len(build.phase_counts), 8)
        self.assertGreater(min(build.phase_counts), 0)
        self.check_shape(build)

    def test_identical_phases(self):
        locked = [trace(40, 1200)] * 20
        with self.assertRaisesRegex(ValueError, "phase coverage"):
            TemplateBuilder().build(locked)
        build = TemplateBuilder(timing="parabolic").build(locked)
        self.assertEqual(build.accepted, len(locked))
        self.assertEqual(max(build.phase_counts), len(locked))
        self.assertEqual(len(build.phase_profiles), 1)
        self.assertEqual(build.phase_profiles[0].count, len(locked))
        self.assertEqual(build.phase_profiles[0].bin_index, build.phase_counts.index(len(locked)))
        self.check_shape(build)

    def test_exact_cdf_bin_edges_and_ties(self):
        # With 15 distinct phases the second mid-rank is exactly 1/10.
        pulses = [trace(40 + (i + 0.5)/15 - 0.5, 1200) for i in range(15)]
        build = TemplateBuilder().build(pulses)
        self.assertEqual(build.phase_counts, (1, 2) * 5)
        repeated = TemplateBuilder().build(pulses + pulses)
        self.assertEqual(repeated.phase_counts, (2, 4) * 5)
        self.assertEqual(repeated.template, build.template)
        with self.assertRaisesRegex(ValueError, "phase coverage"):
            TemplateBuilder(phase_bins=16).build(pulses)

    def test_plateau_vs_two_sample_tie(self):
        pulse = trace(40.5, 1200)
        self.assertEqual(pulse[40], pulse[41])
        plateau = pulse.copy()
        plateau[42] = plateau[41]
        result = TemplateBuilder(timing="parabolic").build([pulse, plateau])
        self.assertEqual(result.accepted, 1)
        self.assertEqual(result.rejected, {"flat_peak": 1})
        result.summary()["rejected"].clear()
        self.assertEqual(result.rejected, {"flat_peak": 1})

    def test_failed_csv_writes_preserve_previous_calibration(self):
        with TemporaryDirectory() as directory:
            target = Path(directory) / "trained.csv"
            with patch("pulsefit.builder.csv.writer", side_effect=OSError("write failed")):
                with self.assertRaisesRegex(OSError, "write failed"):
                    self.positive.save(target)
                self.assertFalse(target.exists())
                target.write_bytes(b"old calibration")
                with self.assertRaisesRegex(OSError, "write failed"):
                    self.positive.save(target, overwrite=True)
            self.assertEqual(target.read_bytes(), b"old calibration")
            self.assertEqual(list(Path(directory).iterdir()), [target])

    def test_held_out_negative_with_missing_peak(self):
        observed = trace(53.26, -1830, pedestal=1200)
        keep = [i for i in range(N_SAMPLES) if i not in (5, 53, 54, 61)]
        fit = TemplateFitter(self.negative.template).fit(
            [observed[i] for i in keep], 53, sample_times=keep,
            sigma=[1.0 + (i % 3) * 0.25 for i in keep],
        )
        self.assertTrue(fit.converged, fit.status)
        self.assertAlmostEqual(fit.times[0], 53.26, delta=0.04)
        self.assertAlmostEqual(fit.scales[0], -1830, delta=20)
        self.assertAlmostEqual(fit.pedestal, 1200, delta=0.1)

    def test_held_out_pair_after_reload(self):
        with TemporaryDirectory() as directory:
            target = Path(directory) / "trained.csv"
            self.positive.save(target)
            with self.assertRaises(FileExistsError):
                self.positive.save(target)
            self.positive.save(target, overwrite=True)
            fitter = TemplateFitter.from_file(target)
        self.assertEqual(fitter.template, self.positive.template)
        true_pulses = [(52.17, 1570), (57.69, 705)]
        observed = [500 + sum(area * gaussian(i - t) for t, area in true_pulses)
                    for i in range(N_SAMPLES)]
        fit = fitter.fit(observed, [52, 58])
        self.assertTrue(fit.converged, fit.status)
        for i, (time, area) in enumerate(true_pulses):
            self.assertAlmostEqual(fit.times[i], time, delta=0.04)
            self.assertAlmostEqual(fit.scales[i], area, delta=area * 0.01)
        self.assertAlmostEqual(fit.pedestal, 500, delta=0.1)

    def test_unsuitable_traces_excluded(self):
        clipped = [min(x, 1500) for x in trace(38, 4000)]
        noisy = [x + 10 * (-1)**i for i, x in enumerate(trace(42, 150))]
        pileup = [x + 700 * gaussian(i - 56) for i, x in enumerate(trace(40, 1300))]
        unsuitable = [
            [900] * N_SAMPLES, trace(3, 1500), trace(138, 1500), trace(41, 40),
            clipped, noisy, trace(45, 1200)[:54], pileup,
        ]
        builder = TemplateBuilder(min_height=20, clip_max=1500)
        build = builder.build(itertools.chain(unsuitable, training()))
        self.assertEqual(build.accepted, N_TRAIN)
        self.assertEqual(build.rejected, {"clipped": 1, "flat": 1, "edge": 2, "weak": 2,
                                          "too_short": 1, "pileup": 1})
        self.assertEqual(build.summary()["input_traces"], N_TRAIN + len(unsuitable))
        self.assertEqual(build.phase_counts, self.positive.phase_counts)
        self.assertEqual(build.template, self.positive.template)
        self.check_shape(build)

    def test_bad_training_data(self):
        for data in ([], [[5] * N_SAMPLES], [[math.nan] * N_SAMPLES], [["bad"] * N_SAMPLES]):
            with self.assertRaises(ValueError):
                TemplateBuilder().build(data)

        with self.assertRaisesRegex(ValueError, "trace 1"):
            TemplateBuilder().build([trace(40, 1200), [math.inf] * N_SAMPLES])
        overflow = [1e308] * N_SAMPLES
        overflow[40] = 1.1e308
        with self.assertRaisesRegex(ValueError, "trace 0.*overflow"):
            TemplateBuilder().build([overflow])

    def test_bad_configuration(self):
        for kwargs in (dict(pre_samples=-1), dict(post_samples=-1), dict(phase_bins=0),
                       dict(baseline_samples=0), dict(min_snr=-1), dict(min_height=math.nan),
                       dict(clip_min=5, clip_max=3), dict(timing="unknown")):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                TemplateBuilder(**kwargs)


if __name__ == "__main__":
    unittest.main()
