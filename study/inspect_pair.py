"""Inspect a sensitive two-hit fit in the reference grid without changing the package."""
import argparse
import json
from pathlib import Path
import subprocess
from unittest.mock import patch

import pulsefit as pf
from .compare import TEMPLATE
from .experiment import injection, selection


def ordered_dot(a, b):
    total = 0.0
    for x, y in zip(a, b, strict=True):
        total += x * y
    return total


def examine(cli):
    noise = 1.65
    _, (adc, *_) = injection(5.25, 1.0, noise, 86)
    model = pf.TemplateFitter.from_file(TEMPLATE)
    choices = dict(sigma=noise, options=selection)
    normal = model.find(adc, **choices)
    # A local sensitivity check. Never used in the benchmark or in the study.
    with patch("pulsefit.core.dot", ordered_dot):
        ordered = model.find(adc, **choices)
    args = [cli, "-", "--template", TEMPLATE, "--noise", str(noise), "--negative",
            "--peak-cutoff", "-100", "--residual-cutoff", "20", "--ratio-cutoff", "0.025",
            "--dead-time", "3", "--scale-cutoff", "30", "--max-pulses", "4"]
    native = json.loads(subprocess.check_output(args, input="\n".join(map(str, adc)), text=True))
    print("5.25 ns, equal pulses, 1.65 ADC noise, event 86")
    for name, row in [("Python", normal.as_dict()), ("Python sequential dot", ordered.as_dict()),
                      ("C++", native)]:
        print(f"{name:24} {len(row['times'])} hits   reduced chi2 {row['reduced_chi2']:.5f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path, help="pulsefit-cpp executable to check")
    examine(parser.parse_args().cli.resolve())
