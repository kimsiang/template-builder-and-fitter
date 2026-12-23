"""Verify both reference calibration files without third-party readers."""

import hashlib
from pathlib import Path
import unittest


class OriginalInputs(unittest.TestCase):
    def test_shared_calibration(self):
        repo = Path(__file__).resolve().parents[1]
        paths = {"data/templates/fitTemplate.root", "data/templates/masterSpline.csv"}
        for line in (repo / "data/SHA256SUMS").read_text(encoding="ascii").splitlines():
            digest, relative = line.split("  ", 1)
            with self.subTest(path=relative):
                self.assertIn(relative, paths)
                paths.remove(relative)
                data = (repo / relative).read_bytes()
                self.assertEqual(hashlib.sha256(data).hexdigest(), digest)
        self.assertEqual(paths, set())
