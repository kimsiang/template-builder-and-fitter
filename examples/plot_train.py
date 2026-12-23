"""Simulate and jointly fit a pulse train, then compare the first and last pulses.

Run from the package root with python3 -m examples.plot_train docs/figures/train.svg.
Only the drawing step requires Matplotlib.
"""

import argparse
from pathlib import Path
import random

from pulsefit import FinderOptions, TemplateFitter


PULSES = ((1000.10, -9850), (1180.25, -9675), (1360.40, -9930), (1540.55, -9650))
PEDESTAL = 1800
SIGMA = 7.5
BLUE = "#1858B8"
ORANGE = "#B3400A"


def simulate_and_fit():
    """Generate integer ADC samples, then find the pulses without time seeds."""
    fitter = TemplateFitter()
    rng = random.Random(7105)
    trace = []
    for sample in range(1670):
        signal = sum(a * fitter.evaluate(sample - t) for t, a in PULSES)
        trace.append(round(PEDESTAL + signal + rng.gauss(0, SIGMA)))

    cuts = FinderOptions(negative_polarity=True, peak_cutoff=-100, residual_cutoff=5 * SIGMA)
    fit = fitter.find(trace, sigma=SIGMA, options=cuts)
    if not fit.converged or len(fit.times) != len(PULSES):
        raise RuntimeError(f"Expected four pulses, found {len(fit.times)} ({fit.status})")
    return fitter, trace, fit


def aligned_samples(trace, fit, time):
    """Use actual samples, with no resampling or fitted shape substitution."""
    x, signal = zip(*((i - time, fit.pedestal - adc) for i, adc in enumerate(trace)
                      if -8 <= i - time <= 23))
    height = max(signal)
    return x, [value / height for value in signal]


def draw(fitter, trace, fit, path):
    from matplotlib import rc_context
    from matplotlib.figure import Figure
    from matplotlib.ticker import MultipleLocator

    style = {
        "font.family": "DejaVu Sans", "font.size": 9.5, "legend.fontsize": 9,
        "axes.labelsize": 10.5, "axes.labelweight": "bold", "axes.linewidth": 0.95,
        "axes.grid": False, "axes.facecolor": "white", "figure.facecolor": "white",
        "legend.fancybox": False, "legend.framealpha": 1, "legend.edgecolor": "black",
        "legend.handlelength": 1.45, "legend.handletextpad": 0.35,
        "svg.fonttype": "path", "svg.hashsalt": "pulsefit-train", "pdf.fonttype": 42,
    }
    with rc_context(style):
        fig = Figure(figsize=(8.4, 2.85))
        train, overlay = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.74, 1]})
        fig.subplots_adjust(left=0.122, right=0.992, top=0.942, bottom=0.228, wspace=0.356)

        lo, hi = 930, 1650
        train.plot(range(len(trace)), trace, "o", color="black", ms=1.6,
                   markeredgewidth=0, zorder=3)
        train.plot(range(len(trace)), fit.model, color="black", lw=0.9)
        fitter = TemplateFitter()
        for i, ((t, amplitude), color) in enumerate(zip(sorted(zip(fit.times, fit.scales)),
                                                       (BLUE, "#007163", "#7441AA", ORANGE)), 1):
            x = [t - 8 + 0.1*j for j in range(425)]
            pulse = [fit.pedestal + amplitude*fitter.evaluate(xx-t) for xx in x]
            train.plot(x, pulse, lw=1.65, color=color, zorder=4)
            train.text(t + 8, -1170, str(i), color=color, fontsize=11.2, fontweight="bold")
        train.set(xlim=(930, 1650), ylim=(-1650, 2220),
                  xlabel="Sample number", ylabel="ADC counts")
        train.xaxis.set_major_locator(MultipleLocator(100))
        train.yaxis.set_major_locator(MultipleLocator(500))

        # Discovery order follows amplitude. The comparison uses chronological order.
        for time, label, color, marker, fill in (
            (min(fit.times), "First pulse", BLUE, "o", BLUE),
            (max(fit.times), "Last pulse", ORANGE, "s", "none"),
        ):
            x, y = aligned_samples(trace, fit, time)
            overlay.plot(x, y, linestyle="none", marker=marker, ms=3.9,
                         color=color, markerfacecolor=fill, markeredgewidth=0.9, label=label)
        overlay.set(xlim=(-8.5, 23.5), ylim=(-0.105, 1.08))
        overlay.set_xlabel("Relative time (samples)", loc="right")
        overlay.set_ylabel("Normalized amplitude", loc="top")
        overlay.xaxis.set_major_locator(MultipleLocator(5))
        overlay.yaxis.set_major_locator(MultipleLocator(0.2))
        overlay.legend(loc="upper right", labelspacing=0.25, borderpad=0.27, handlelength=0.92, handletextpad=0.23).get_frame().set_linewidth(0.6)

        for ax in (train, overlay):
            ax.minorticks_on()
            ax.tick_params(which="both", direction="in", top=True, right=True)
            ax.tick_params(which="major", length=5, width=0.9)
            ax.tick_params(which="minor", length=2.5, width=0.6)
        metadata = {"Date": None} if path.suffix.lower() == ".svg" else None
        fig.savefig(path, dpi=300, metadata=metadata)
        if path.suffix.lower() == ".svg":
            # Strip the redundant trailing spaces Matplotlib writes on path segments.
            lines = path.read_text(encoding="utf-8").splitlines()
            path.write_text("".join(line.rstrip() + "\n" for line in lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Output path (.svg, .png or .pdf)")
    args = parser.parse_args()
    if args.output.suffix.lower() not in {".svg", ".png", ".pdf"}:
        parser.error("Choose an SVG, PNG or PDF filename")
    fitter, trace, fit = simulate_and_fit()
    print(f"Pedestal {fit.pedestal:.4f} ADC, reduced chi2 {fit.chi2:.6f}, ndof {fit.ndof}")
    for time, scale in sorted(zip(fit.times, fit.scales)):
        print(f"Time {time:.6f} samples, scale {scale:.3f}")
    args.output.parent.mkdir(exist_ok=True, parents=True)
    draw(fitter, trace, fit, args.output)


if __name__ == "__main__":
    main()
