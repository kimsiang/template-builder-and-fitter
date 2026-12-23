"""Recreate the C++ guide figure with Python, NumPy and Matplotlib."""

import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from matplotlib import rc_context
from matplotlib.figure import Figure
from matplotlib.ticker import MultipleLocator
import numpy as np


def run_example(build, work):
    """Use the native executables for all waveform generation and fitting."""
    def run(program, *args):
        return subprocess.check_output([build / program, *args], cwd=work, text=True)

    run("pulsefit_demo_data", "demo")
    run("templateBuilder-cpp", "demo/calibration", "--negative", "--clip-min", "-1000",
        "-o", "shape.csv")
    pair = "demo/raw/overlap.csv"
    fit = json.loads(run("pulsefit-cpp", pair, "--template", "shape.csv", "--negative",
                         "--peak-cutoff", "-100", "--residual-cutoff", "20",
                         "--max-pulses", "4", "--diagnostics"))
    if not fit["converged"] or len(fit["times"]) != 2:
        raise RuntimeError("Expected a converged two-pulse fit")
    t, y, sigma = np.loadtxt(work / pair, delimiter=",", skiprows=1, unpack=True)
    shape = np.genfromtxt(work / "shape.csv", delimiter=",", names=True, skip_header=2)
    pulses = sorted(zip(fit["times"], fit["scales"], strict=True))
    pedestal = fit["pedestal"]

    def components(x):
        return np.array([scale * np.interp(x - time, shape["time"], shape["value"],
                                            left=0, right=0) for time, scale in pulses])

    # Check all samples, even those outside the displayed window.
    model = pedestal + components(t).sum(axis=0)
    pulls = np.array(fit["weighted_residuals"])
    np.testing.assert_allclose(model, fit["model"], atol=1e-9, rtol=0)
    np.testing.assert_allclose((y - model) / sigma, pulls, atol=1e-9, rtol=0)

    x = np.linspace(23.5, 56.5, 3301)
    curves = components(x)
    fig = Figure(figsize=(6.7, 3.6), facecolor="white")
    ax, lower = fig.subplots(2, sharex=True, height_ratios=(3.3, 1))
    fig.subplots_adjust(left=0.119, right=0.986, bottom=0.162, top=0.884, hspace=0.065)
    for axis in (ax, lower):
        axis.tick_params(which="both", direction="in", top=True, right=True, labelsize=9)
        axis.tick_params(which="major", length=4)
        axis.xaxis.set_major_locator(MultipleLocator(5))
        axis.xaxis.set_minor_locator(MultipleLocator(1))
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(-660, 200)
    ax.yaxis.set_major_locator(MultipleLocator(200))
    ax.yaxis.set_minor_locator(MultipleLocator(50))
    ax.set_ylabel("ADC counts", fontsize=10, fontweight="bold")
    ax.plot(t, y, "ko", markersize=3.4, zorder=5, label="ADC samples")
    ax.plot(x, pedestal + curves.sum(axis=0), "k-", lw=1.15, zorder=3, label="Combined fit")
    ax.plot(x, pedestal + curves[0], color="#1858B8", ls="--", lw=1.8, label="Pulse 1")
    ax.plot(x, pedestal + curves[1], color="#A34308", ls=":", lw=1.8,
            dash_capstyle="round", label="Pulse 2")
    gap = pulses[1][0] - pulses[0][0]
    ax.text(0.785, 0.39, f"Δt = {gap:.2f} samples", ha="center", va="center",
            transform=ax.transAxes, fontsize=11, fontweight="bold")
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.025), frameon=False,
              borderaxespad=0, handletextpad=0.5, columnspacing=1.5, fontsize=9.5)
    lower.axhspan(-1, 1, facecolor="#DDEAF8")
    lower.axhline(0, color="#475569", lw=0.65)
    lower.plot(t, pulls, "ko", markersize=3)
    lower.set_ylim(-3.3, 3.3)
    lower.yaxis.set_major_locator(MultipleLocator(2))
    lower.yaxis.set_minor_locator(MultipleLocator(1))
    lower.set_ylabel("Pull", fontsize=10, fontweight="bold")
    lower.set_xlabel("Sample number", fontsize=10, fontweight="bold")
    fig.align_ylabels()
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="Directory containing the three C++ executables")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1]
                        / "docs/figures/cpp-pair.png")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp, rc_context({"font.sans-serif": ["Inter", "DejaVu Sans"]}):
        figure = run_example(args.build.resolve(), Path(tmp))
        args.output.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(args.output, dpi=360)
        print(args.output)
