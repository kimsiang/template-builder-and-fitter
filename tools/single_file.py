"""Build the self-contained pulsefit.py from the tested Python modules and CSV."""
import argparse
import ast
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "pulsefit"


def flatten(path):
    """Preserve comments and readable code, removing package-only imports."""
    code = path.read_text(encoding="utf-8")
    tree = ast.parse(code)
    skip = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and (node.level or node.module == "__future__"):
            skip.update(range(node.lineno, node.end_lineno + 1))
        if isinstance(node, ast.If) and isinstance(node.test, ast.Name) and node.test.id == "TYPE_CHECKING":
            skip.update(range(node.lineno, node.end_lineno + 1))
    lines = [text for i, text in enumerate(code.splitlines(), 1) if i not in skip]
    return "\n".join(lines).strip()


def build(output):
    pieces = ['''#!/usr/bin/env python3
"""PulseFit 1.1 for Python 3.10+ with the masterSpline calibration embedded.

Run python3 pulsefit.py --demo or import TemplateFitter and call fitter.find(adc).
Build a calibration with python3 pulsefit.py build calibration/ -o template.csv.
Use --plot fit.pdf with Matplotlib. Only direct ROOT input requires uproot.
Based on Aaron Fienberg's fitter and Kim Siang Khaw's 2016 module settings.
"""
from __future__ import annotations

import io


def _open_default():
    return io.StringIO(_MASTER_CSV)
''']
    for name in ("_validation", "templates", "_linear", "core", "finder", "retry", "waveforms", "builder", "builder_cli", "plotting", "cli", "__init__"):
        pieces.append(flatten(PACKAGE / f"{name}.py"))
    csv_data = (PACKAGE.parent / "data/templates/masterSpline.csv").read_text(encoding="ascii")
    pieces.append('# Original 1,000 TSpline3 knots and coefficients (x,y,b,c,d).\n'
                  + '_MASTER_CSV = """' + csv_data + '"""')
    pieces.append(flatten(PACKAGE / "__main__.py"))
    source = "\n\n\n".join(pieces) + "\n"
    ast.parse(source)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(source, encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, default=Path("dist/pulsefit.py"))
    build(parser.parse_args().output)
