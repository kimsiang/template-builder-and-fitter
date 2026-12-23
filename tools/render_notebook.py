#!/usr/bin/env python3
"""Publish a saved notebook as offline HTML and a checked A4 PDF.

Requires Pandoc and, for PDF output, Playwright with Chromium. Pygments is
optional. Only saved cells and outputs are rendered. No cells are executed.
"""
from __future__ import annotations

import argparse
import base64
from html import escape
import json
import os
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
TITLE = "PulseFit for Python and C++"


def text(value):
    """Notebook text and image data can be a string or a list of chunks."""
    return value if isinstance(value, str) else "".join(value)


def markdown(source):
    syntax = ("markdown-raw_html-raw_tex-smart+tex_math_single_backslash"
              "-citations-implicit_figures-auto_identifiers")
    result = subprocess.run(
        ["pandoc", "-f", syntax, "-t", "html5", "--mathml", "--no-highlight", "--wrap=none"],
        input=source, capture_output=True, encoding="utf-8", check=False,
    )
    if result.returncode:
        raise ValueError(result.stderr)
    if result.stderr:
        print(result.stderr.strip())
    html = result.stdout.strip()
    # Independent horizontal scrolling on phones keeps wide tables and
    # display equations from enlarging the whole document.
    html = html.replace("<table", '<div class="scroll" tabindex="0"><table')
    html = html.replace("</table>", "</table></div>")
    html = re.sub(r'<p>(<math display="block".*?</math>)</p>',
                  r'<div class="scroll" tabindex="0">\1</div>', html, flags=re.S)
    return f'<div class="prose">{html}</div>'


def python_code(source):
    try:
        from pygments import highlight
        from pygments.formatters import HtmlFormatter
        from pygments.lexers import PythonLexer
    except ImportError:
        return escape(source)
    return highlight(source, PythonLexer(stripnl=False), HtmlFormatter(nowrap=True)).rstrip("\n")


def output_html(output, metadata, section):
    kind = output["output_type"]
    if kind == "error":
        raise ValueError(f"saved notebook error: {output.get('ename')} {output.get('evalue')}")
    data = output.get("data", {})
    for mime in ("image/png", "image/svg+xml", "image/jpeg"):
        if mime not in data:
            continue
        width = metadata.get("width", 100)
        if type(width) is not int or not 1 <= width <= 100:
            raise ValueError("figure width must be an integer from 1 to 100")
        payload = text(data[mime])
        if mime == "image/svg+xml":
            payload = base64.b64encode(payload.encode("utf-8")).decode("ascii")
        else:
            payload = "".join(payload.split())
            base64.b64decode(payload, validate=True)
        alt = escape(metadata.get("alt") or f"Figure for {section}")
        return (f'<figure><img alt="{alt}" style="--width:{width}%" '
                f'src="data:{mime};base64,{payload}"></figure>')
    if "text/markdown" in data:
        return markdown(text(data["text/markdown"]))
    if kind == "stream":
        value = text(output["text"])
    elif "text/plain" in data:
        value = text(data["text/plain"])
    else:
        raise ValueError(f"missing offline representation for {kind} output {list(data)}")
    value = re.sub(r"\x1b\[[0-9;]*m", "", value).rstrip("\n")
    return f'<pre tabindex="0" aria-label="Output" class="result">{escape(value)}</pre>'


def render_cell(cell, section):
    meta = cell.get("metadata", {})
    source = text(cell["source"]).rstrip("\n")
    if cell["cell_type"] == "markdown":
        html = markdown(source)
        for name, data in cell.get("attachments", {}).items():
            payload = "".join(text(data["image/png"]).split())
            base64.b64decode(payload, validate=True)
            html = html.replace(f'src="attachment:{escape(name)}"',
                                f'src="data:image/png;base64,{payload}"')
        if 'src="attachment:' in html:
            raise ValueError("unresolved notebook image attachment")
        return html
    if cell["cell_type"] != "code":
        raise ValueError(f"unsupported cell type {cell['cell_type']}")
    parts = []
    if source.strip():
        code = (f'<pre tabindex="0" aria-label="Python source"><code>'
                f'{python_code(source)}</code></pre>')
        if meta.get("compact"):
            caption = meta.get("caption") or "Show utility code"
            label = re.sub(r"^show\s+", "", caption, flags=re.I)
            label = label[:1].upper() + label[1:]
            code = (f'<details><summary>{escape(caption)}</summary>{code}</details>'
                    f'<div class="caption paper">{escape(label)}</div>')
        parts.append(code)
    parts.extend(output_html(o, meta, section) for o in cell.get("outputs", []))
    return '<div class="cell">' + "".join(parts) + "</div>"


def document(path):
    pages = {}
    for index, cell in enumerate(json.loads(path.read_text(encoding="utf-8"))["cells"], 1):
        number = cell.get("metadata", {}).get("page")
        if type(number) is not int or number < 1 or number not in (len(pages), len(pages) + 1):
            raise ValueError(f"cell {index}: metadata.page must run consecutively from 1")
        pages.setdefault(number, []).append(cell)
    if not pages:
        raise ValueError("notebook has no cells")
    links, sheets = [], []
    for number, cells in pages.items():
        section = cells[0]["metadata"].get("section") or f"Page {number}"
        name = escape(section)
        language = {"cpp": "C++", "compare": "PYTHON &amp; C++"}.get(
            cells[0]["metadata"].get("language"), "PYTHON")
        links.append(f'<li><a href="#page-{number}">{name}</a></li>')
        compact = any(c["metadata"].get("compact") for c in cells)
        note = "Utility code is available in the notebook and HTML." if compact else escape(path.name)
        try:
            content = "\n".join(render_cell(cell, section) for cell in cells)
        except ValueError as exc:
            raise ValueError(f"page {number}: {exc}") from exc
        sheets.append(f"""
<article class="sheet" data-language="{language}" id="page-{number}" aria-label="{name}">
<header><b>PULSEFIT &nbsp; / &nbsp; {language}</b><span>{name}</span></header>
<div class="content">{content}</div>
<footer><a class="screen" href="#contents">Contents</a><span class="paper">{note}</span>
<strong>{number:02d} / {len(pages):02d}</strong></footer>
</article>""")
    css = Path(__file__).with_name("notebook.css").read_text(encoding="utf-8")
    html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; img-src data:">
<title>{TITLE}</title><style>{css}</style></head>
<body><nav aria-label="Contents" id="contents"><details><summary>Contents</summary>
<ol>{''.join(links)}</ol></details></nav><main>{''.join(sheets)}</main></body></html>
"""
    return html, len(pages)


CHECK_PRINT = """() => Array.from(document.querySelectorAll('.sheet'), sheet => {
    const content = sheet.querySelector('.content');
    const footer = sheet.querySelector('footer');
    const room = (footer.getBoundingClientRect().top -
                  content.getBoundingClientRect().bottom) * 25.4 / 96;
    const wide = [...sheet.querySelectorAll('pre,.scroll,header,footer,.prose,.cell')].filter(
        el => el.clientWidth && el.scrollWidth > el.clientWidth + 1
    ).map(el => el.textContent.trim().slice(0, 50));
    return {room, wide};
})"""


def print_pdf(html_path, pdf_path, chromium, expected):
    from playwright.sync_api import sync_playwright

    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(executable_path=chromium, args=["--disable-gpu"])
        page = browser.new_page(offline=True)
        page.goto(html_path.resolve().as_uri())
        page.evaluate("document.fonts.ready")
        page.evaluate("Promise.all([...document.images].map(img => img.decode()))")
        if page.evaluate("[...document.images].some(img => !img.naturalWidth)"):
            raise ValueError("figure did not load")
        for width in (390, 768, 1280):
            page.set_viewport_size({"width": width, "height": 900})
            page.evaluate("document.querySelectorAll('details').forEach(el => el.open = true)")
            if page.evaluate("document.documentElement.scrollWidth > innerWidth"):
                raise ValueError(f"HTML overflows at {width}px")
        page.emulate_media(media="print")
        checks = page.evaluate(CHECK_PRINT)
        failed = len(checks) != expected
        for number, check in enumerate(checks, 1):
            room, wide = check["room"], check["wide"]
            ok = room >= 2 and not wide
            failed |= not ok
            status = "OK" if ok else "OVERFLOW"
            print(f"Page {number:02d}  {status:8s}  {room:6.1f} mm before footer")
            if wide:
                print("    Wide content:", *dict.fromkeys(wide), sep="\n    ")
        if failed:
            raise ValueError("adjust the listed pages to leave at least 2 mm before each footer")
        pdf = page.pdf(format="A4", prefer_css_page_size=True, print_background=True,
                       tagged=True, outline=True)
        browser.close()
    # Chromium emits one uncompressed /Type /Page dictionary per PDF sheet.
    actual = len(re.findall(rb"/Type\s*/Page\b", pdf))
    if actual != expected:
        raise ValueError(f"expected {expected} A4 pages, detected {actual}")
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    pdf_path.write_bytes(pdf)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "PulseFit-Tutorial.ipynb")
    parser.add_argument("--html", type=Path, default=ROOT / "docs/PulseFit-Tutorial.html")
    parser.add_argument("--pdf", type=Path, default=ROOT / "docs/PulseFit-Tutorial.pdf")
    parser.add_argument("--html-only", action="store_true", help="skip Chromium checks and PDF")
    parser.add_argument("--chromium", default=os.getenv("CHROMIUM_PATH"),
                        help="Chromium path (default CHROMIUM_PATH or Playwright installation)")
    args = parser.parse_args()
    if len({p.resolve() for p in (args.input, args.html, args.pdf)}) != 3:
        parser.error("use distinct notebook, HTML and PDF paths")
    try:
        html, count = document(args.input)
        args.html.parent.mkdir(parents=True, exist_ok=True)
        args.html.write_text(html, encoding="utf-8")
        print(f"Wrote {args.html}")
        if not args.html_only:
            print_pdf(args.html, args.pdf, args.chromium, count)
            print(f"Wrote {args.pdf}")
    except (OSError, ImportError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
