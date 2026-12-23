"""Extract the pulse-finding explanation and its measured phase plot from the notebook."""
import base64
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "docs/method.md"
FIGURE = ROOT / "docs/figures/phase-interleaving.png"


def export(cells):
    blocks = [
        "# How PulseFit builds a template and finds pulses",
        "Read the [executed notebook](../PulseFit-Tutorial.ipynb) for the complete "
        "example, or continue to the [C++ walkthrough](cpp/README.md) or "
        "[Python quick start](../pulsefit/README.md).",
    ]
    png = None
    for cell in cells:
        key = cell["id"]
        if key in ("pulsefit-02-04", "pulsefit-04-10") or key.startswith("method-"):
            source = "".join(cell["source"]).strip()
            if cell["cell_type"] == "markdown":
                source = re.sub(r"^## \d+a?\s+", "## ", source)
                # Put display math on separate lines for GitHub.
                blocks.append(re.sub(r"^\$\$(.+)\$\$$", r"$$\n\1\n$$", source, flags=re.M))
            elif key == "method-phase-plot":
                output, = (o for o in cell["outputs"] if "image/png" in o.get("data", {}))
                png = base64.b64decode("".join(output["data"]["image/png"]))
                blocks.append(f'![{cell["metadata"]["alt"]}](figures/{FIGURE.name})')
            elif key == "method-linear-check":
                output, = cell["outputs"]
                result = "".join(output["text"]).strip()
                blocks.append("The following cell uses `pair`, `fitter` and `two` "
                              "from the [notebook](../PulseFit-Tutorial.ipynb).")
                blocks.append(f"```python\n{source}\n```\n\n```text\n{result}\n```")
    if png is None:
        raise ValueError("Run and save the notebook before exporting the method page")
    return "\n\n".join(blocks) + "\n", png


if __name__ == "__main__":
    notebook = json.loads((ROOT / "PulseFit-Tutorial.ipynb").read_text(encoding="utf-8"))
    page, figure = export(notebook["cells"])
    PAGE.write_text(page, encoding="utf-8")
    FIGURE.write_bytes(figure)
