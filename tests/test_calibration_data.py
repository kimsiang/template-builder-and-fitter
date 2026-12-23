"""Checks for the synthetic single-channel calibration example."""

from pathlib import Path
from statistics import mean, pstdev
from tempfile import TemporaryDirectory
import unittest

from examples.calibration_data import (
    CLIP_LOW, PEDESTAL, SIGMA, generate_calibration, generate_raw, write_dataset,
)
from pulsefit import TemplateFitter, read_waveform


class CalibrationDataTests(unittest.TestCase):
    def test_isolated_pulses_and_quality_cases(self):
        data = generate_calibration()
        self.assertEqual(len(data), 403)
        phase_counts = [0] * 10
        baseline = []
        for waveform in data[:-3]:
            self.assertEqual(waveform.time, tuple(range(128)))
            self.assertEqual(waveform.sigma, (SIGMA,) * 128)
            adc = waveform.value
            self.assertEqual(len(adc), 128)
            self.assertTrue(CLIP_LOW < min(adc) < -400)
            baseline.extend(adc[:14])
            i = adc.index(min(adc))
            self.assertIn(i, (35, 36))
            # A local parabola gives an independent check of phase coverage.
            left, center, right = adc[i-1:i+2]
            offset = (left - right) / (2 * (left - 2*center + right))
            phase_counts[int((offset % 1) * 10)] += 1
        self.assertTrue(all(20 < n < 60 for n in phase_counts), phase_counts)
        self.assertAlmostEqual(mean(baseline), PEDESTAL, delta=0.15)
        self.assertAlmostEqual(pstdev(baseline), SIGMA, delta=0.1)
        flat, edge, clipped = data[-3:]
        self.assertEqual(set(flat.value), {PEDESTAL})
        self.assertEqual(edge.value.index(min(edge.value)), 1)
        self.assertEqual(min(clipped.value), CLIP_LOW)
        self.assertGreaterEqual(clipped.value.count(CLIP_LOW), 2)

    def test_raw_injections_and_independent_generation(self):
        raw = generate_raw()
        self.assertEqual(set(raw), {"single", "overlap"})
        training = generate_calibration(10)
        self.assertEqual(generate_raw(), raw)
        self.assertEqual(generate_calibration(10), training)
        fitter = TemplateFitter()
        for name, (waveform, shifts, scales) in raw.items():
            self.assertNotIn(waveform, training)
            self.assertEqual(len(shifts), 1 if name == "single" else 2)
            self.assertTrue(all(scale < 0 for scale in scales))
            if name == "overlap":
                self.assertTrue(4 < shifts[1] - shifts[0] < 6)
            residuals = []
            for t, value in zip(waveform.time, waveform.value, strict=True):
                signal = sum(s * fitter.evaluate(t - t0)
                             for t0, s in zip(shifts, scales, strict=True))
                residuals.append(value - PEDESTAL - signal)
            self.assertAlmostEqual(mean(residuals), 0, delta=0.5)
            self.assertAlmostEqual(pstdev(residuals), SIGMA, delta=0.4)

    def test_csv_round_trip_and_overwrite(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp) / "example"
            self.assertEqual(write_dataset(folder, count=5), folder)
            paths = sorted((folder / "calibration").glob("*.csv"))
            self.assertEqual([read_waveform(path) for path in paths], generate_calibration(5))
            for name, (waveform, _, _) in generate_raw().items():
                self.assertEqual(read_waveform(folder / "raw" / f"{name}.csv"), waveform)
            paths[0].write_text("changed", encoding="ascii")
            with self.assertRaises(FileExistsError):
                write_dataset(folder, count=5)
            self.assertEqual(paths[0].read_text(encoding="ascii"), "changed")
            write_dataset(folder, count=5, overwrite=True)
            self.assertEqual(read_waveform(paths[0]), generate_calibration(5)[0])
            # A smaller dataset would leave stale training files behind.
            with self.assertRaises(FileExistsError):
                write_dataset(folder, count=3, overwrite=True)

    def test_invalid_count(self):
        for count in (0, -1, 4.5, True):
            with self.subTest(count=count), self.assertRaises(ValueError):
                generate_calibration(count)


if __name__ == "__main__":
    unittest.main()
