"""Check the archived inputs even when ROOT and uproot are unavailable."""

import hashlib
from pathlib import Path
import unittest


class OriginalInputs(unittest.TestCase):
    def test_original_sources_and_calibration(self):
        repo = Path(__file__).resolve().parents[1]
        paths = {p for p in (repo / "cpp/original").rglob("*")
                 if p.name == "CMakeLists.txt" or p.suffix in {".cc", ".cxx", ".hh"}}
        paths.add(repo / "examples/fitTemplate.root")
        checksums = (repo / "cpp/SHA256SUMS").read_text(encoding="ascii").splitlines()
        for line in checksums:
            digest, relative = line.split("  ", 1)
            path = repo / relative
            with self.subTest(path=relative):
                self.assertIn(path, paths)
                paths.remove(path)
                self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), digest)
        self.assertEqual(paths, set())
