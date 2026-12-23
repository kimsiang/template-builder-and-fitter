"""Cross-check the editable notebook against the study runner and archived data."""
import ast
import gzip
import hashlib
import json
from pathlib import Path
import unittest

import pulsefit as pf
from study import experiment
from tools.sync_cpp_guide import LABELS, chapter
from tools.export_method import FIGURE, PAGE, export

ROOT = Path(__file__).resolve().parents[1]


def definitions(text):
    for node in ast.parse(text).body:
        if isinstance(node, ast.FunctionDef):
            yield node.name, ast.dump(node, include_attributes=False)


class NotebookTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cells = json.loads((ROOT / "PulseFit-Tutorial.ipynb").read_text(encoding="utf8"))["cells"]
        cls.cells = cells
        cls.code = ["".join(c["source"]) for c in cells if c["cell_type"] == "code"]
        cls.outputs = [o for c in cells for o in c.get("outputs", [])]

    def test_cpp_chapter_matches_github_guide(self):
        start = len(self.cells) - len(LABELS)
        guides = list(chapter(self.cells[start - 1]["metadata"]["page"] + 1))
        self.assertEqual(self.cells[start:], guides, "Run python3 tools/sync_cpp_guide.py")
        self.assertEqual(sum("attachments" in c for c in guides), 1)

    def test_method_page_uses_executed_notebook(self):
        page, png = export(self.cells)
        self.assertEqual(PAGE.read_text(encoding="utf-8"), page, "Run python3 tools/export_method.py")
        self.assertEqual(FIGURE.read_bytes(), png, "Run python3 tools/export_method.py")

    def test_saved_execution(self):
        self.assertFalse([o for o in self.outputs if o["output_type"] == "error"])
        self.assertGreaterEqual(sum("image/png" in o.get("data", {}) for o in self.outputs), 7)
        stdout = "".join("".join(o["text"]) for o in self.outputs if o.get("name") == "stdout")
        self.assertIn(f"PulseFit {pf.__version__}", stdout)

    def test_scoring_and_injection_parity(self):
        implementations = dict(item for cell in self.code for item in definitions(cell))
        for name in ["analysis.py", "experiment.py"]:
            source = (ROOT / "study" / name).read_text(encoding="utf8")
            for func, code in definitions(source):
                with self.subTest(function=func):
                    self.assertEqual(implementations[func], code)

    def test_reference_config_and_event_checksums(self):
        namespace = dict(vars(experiment), jobs=list(experiment.design()), hashlib=hashlib,
                         fitter=pf.TemplateFitter.from_file(ROOT / "study/channel00_laser.csv"))
        config = next(cell for cell in self.code if cell.startswith("def configuration("))
        exec(config, namespace)
        self.assertEqual(namespace["configuration"](), namespace["signature"])
        for name in ("trials", "holdout"):
            with gzip.open(ROOT / f"study/{name}.csv.gz", "rb") as data:
                self.assertEqual(hashlib.sha256(data.read()).hexdigest(), namespace["digests"][name])
