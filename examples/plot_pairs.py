"""Generate a two-panel synthetic pileup comparison using actual Python fit results."""
from pathlib import Path
from random import Random
import sys

import matplotlib.pyplot as plt

from pulsefit import FinderOptions, TemplateFitter, Waveform, plot_fit

PERIOD_NS = 1.25   # Illustrative conversion for these synthetic examples only.


def make_pair(fitter, gap_ns):
    rng = Random(100 + round(gap_ns * 10))
    t1 = 10.55
    t2 = t1 + gap_ns / PERIOD_NS
    times = tuple(range(45))
    values = tuple(round(1775 - 6620 * fitter.evaluate(t - t1)
                        - 7140 * fitter.evaluate(t - t2) + rng.gauss(0, 4)) for t in times)
    data = Waveform(times, values, (4.0,) * len(times))
    cuts = FinderOptions(negative_polarity=True, peak_cutoff=1200, residual_cutoff=28)
    result = data.fit(fitter, options=cuts)
    if not result.converged or len(result.times) != 2:
        raise RuntimeError(f"pair search failed at {gap_ns} ns: {result.status}")
    return data, result


def main(paths):
    fitter = TemplateFitter()
    fig, axes = plt.subplots(1, 2, figsize=(8.48, 3.45), facecolor="white")
    fig.subplots_adjust(left=0.112, bottom=0.17, right=0.987, top=0.846, wspace=0.39)
    for ax, gap in zip(axes, (4.6, 9.8)):
        data, result = make_pair(fitter, gap)
        fit_gap = (max(result.times) - min(result.times)) * PERIOD_NS
        print(f"Injected {gap:.1f} ns, fitted {fit_gap:.6f} ns, chi2/ndof {result.chi2:.4f}")
        plot_fit(fitter, data, result, ax=ax, sample_period_ns=PERIOD_NS, legend=False)
        ax.tick_params(labelsize=11.25)
        ax.set_ylim(-1100, 2250)
        ax.set_yticks(range(-1000, 2001, 500))
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.54, 0.998), ncol=4,
               frameon=False, handlelength=3.1, fontsize=11.6, columnspacing=2.5)
    for filename in paths or ["pulse-pairs.pdf"]:
        fig.savefig(Path(filename), dpi=360, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1:])
