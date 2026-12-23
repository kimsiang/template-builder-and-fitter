#!/usr/bin/env python3
"""Embed the GitHub C++ walkthrough and its figure as offline notebook pages."""
import base64
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "PulseFit-Tutorial.ipynb"
GUIDE = ROOT / "docs/cpp/README.md"
FIGURE = ROOT / "docs/figures/cpp-pair.png"
LABELS = ("Build and test", "First fit", "Build a template", "Check the pair",
          "Detector data", "Library example", "Troubleshooting")


def chapter(start_page):
    pages = GUIDE.read_text(encoding="utf-8").split("\n---\n")
    for index, (page, label) in enumerate(zip(pages, LABELS, strict=True)):
        source = page.strip()
        cell = {"cell_type": "markdown", "id": f"cpp-step-{index + 1}",
                "metadata": {"page": start_page + index, "language": "cpp",
                             "section": f"C++ · {label}"}}
        link = f"(../figures/{FIGURE.name})"
        if link in source:
            data = base64.b64encode(FIGURE.read_bytes()).decode("ascii")
            cell["attachments"] = {FIGURE.name: {"image/png": data}}
            source = source.replace(link, f"(attachment:{FIGURE.name})")
        cell["source"] = source.splitlines(keepends=True)
        yield cell


def main():
    book = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    cells = [c for c in book["cells"] if not c["id"].startswith("cpp-step-")]
    start_page = cells[-1]["metadata"]["page"] + 1
    book["cells"] = cells + list(chapter(start_page))
    NOTEBOOK.write_text(json.dumps(book, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Updated {len(LABELS)} C++ pages starting at page {start_page}")


if __name__ == "__main__":
    main()
