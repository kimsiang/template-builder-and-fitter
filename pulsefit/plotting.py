"""Optional Matplotlib plots of a fit and its individual pulse contributions."""

from __future__ import annotations

from bisect import bisect_left
import math

from .core import FitResult, TemplateFitter
from .waveforms import Waveform


# Components are ordered by fitted time, independent of discovery/seed order.
_PULSE_COLORS = ("#1858B8", "#B3400A", "#007163", "#7441AA", "#B01954",
                 "#635206", "#00647F", "#624034")
_STROKES = ((0, (4.5, 2.0)), (0, (1.0, 1.55)), (0, (5, 1.5, 1, 1.5)), (0, (2, 2)))


def _pyplot():
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError("plotting requires Matplotlib: python -m pip install matplotlib") from exc
    return plt


def _label_position(curves, xlim, ylim):
    """Select a clear area inside the axes for the separation label."""
    # Prefer the right side, like the experimental plots, if it is free.
    candidates = [(x, y) for x in (0.715, 0.285, 0.5) for y in (0.45, 0.28, 0.68, 0.14, 0.86)]
    def penalty(pos):
        x, y = pos
        score = 0
        for xx, yy in curves:
            for a, b in zip(xx, yy):
                u = (a - xlim[0]) / (xlim[1] - xlim[0])
                v = (b - ylim[0]) / (ylim[1] - ylim[0])
                if abs(u-x) < 0.24 and abs(v-y) < 0.115:
                    score += 1
        return score
    for pos in candidates:
        if penalty(pos) == 0:
            return pos
    return min(candidates, key=penalty)


def _plot_limits(waveform, sample_period_ns, window):
    """Check plot options before fitting, even on a waveform the finder rejects."""
    period = 1.0 if sample_period_ns is None else float(sample_period_ns)
    if not math.isfinite(period) or period <= 0:
        raise ValueError("sample period must be positive and finite")
    if window is None:
        lo, hi = waveform.time[0], waveform.time[-1]
    else:
        lo, hi = map(float, window)
    if not (math.isfinite(lo) and math.isfinite(hi) and lo < hi):
        raise ValueError("expected an increasing, finite sample window")
    first = bisect_left(waveform.time, lo)
    if first == len(waveform.time) or waveform.time[first] > hi:
        raise ValueError("window contains no waveform samples")
    if not (math.isfinite(lo * period) and math.isfinite(hi * period)
            and lo * period < hi * period and math.isfinite((hi - lo) * period)):
        raise ValueError("plot time range exceeds numeric precision")
    return period, lo, hi


def _plot_grid(fitter, times, lo, hi):
    """Keep sub-sample resolution on sparse traces with long gaps."""
    def segment(start, end):
        count = max(1200, math.ceil(min(50000, (end - start) * 28)))
        return [start + (end - start) * j / count for j in range(count + 1)]

    if (hi - lo) * 28 <= 50000:
        return segment(lo, hi)
    # A capped uniform grid could step over an entire pulse. Outside the
    # template support the model is exactly the common pedestal.
    grid = {lo, hi}
    for time in times:
        start = max(lo, time + fitter.template.t_min)
        end = min(hi, time + fitter.template.t_max)
        if start < end:
            grid.update(segment(start, end))
            # Roundoff in (time + edge) - time can move an endpoint
            # just inside support. Anchor the zero signal in adjacent gaps.
            if lo < start:
                grid.add(math.nextafter(start, lo))
            if end < hi:
                grid.add(math.nextafter(end, hi))
    return sorted(grid)


def plot_fit(fitter: TemplateFitter, waveform: Waveform, result: FitResult, *,
             ax=None, sample_period_ns: float | None = None, window=None,
             legend: bool = True, annotate: bool = True):
    """Draw ADC data, the sum and individual pulses on a common pedestal.

    The input window is always in the original sample coordinates. If supplied,
    sample_period_ns multiplies both the plotted time and the fitted separation.
    The dots are the supplied waveform. Curves are predictions from the
    supplied fitter and parameters, so a different waveform can be overlaid
    if its sample coordinates share the same origin and units. Returns a
    Matplotlib Axes. Rendering never changes the fit result.
    """
    if (not result.converged or not result.times or result.pedestal is None
            or len(result.scales) != len(result.times)):
        raise ValueError("plot_fit requires a successful fit")
    period, lo, hi = _plot_limits(waveform, sample_period_ns, window)
    samples = [(t * period, y) for t, y in zip(waveform.time, waveform.value) if lo <= t <= hi]

    plt = _pyplot()
    from matplotlib.ticker import AutoMinorLocator, MaxNLocator
    if ax is None:
        rows = math.ceil((2 + len(result.times))/4) if legend else 0
        fig, ax = plt.subplots(figsize=(7.05, 3.45 + 0.30*rows), facecolor="white")
        fig.subplots_adjust(left=0.125, bottom=0.163, right=0.974, top=0.96-0.076*rows)

    # Smooth curves use the same interpolated template as the solver, even
    # between ADC samples. Only the total includes the pedestal exactly once.
    grid = _plot_grid(fitter, result.times, lo, hi)
    tx = [t * period for t in grid]
    pairs = sorted(zip(result.times, result.scales))
    baseline = result.pedestal
    components = [[scale * fitter.evaluate(x-t) for x in grid] for t, scale in pairs]
    total = [baseline + sum(row) for row in zip(*components)]
    xdata, ydata = zip(*samples)
    ax.set_facecolor("white")
    ax.grid(False, which="both")
    ax.plot(xdata, ydata, linestyle="none", color="black", marker="o", ms=3.6,
            mew=0, zorder=5, label="ADC samples")
    ax.plot(tx, total, color="black", linewidth=1.45, zorder=2, label="Combined fit")
    curves = [(xdata, ydata), (tx, total)]
    if len(pairs) > 1:
        for i, pulse in enumerate(components):
            curve = [baseline + v for v in pulse]
            ax.plot(tx, curve, color=_PULSE_COLORS[i % len(_PULSE_COLORS)],
                    linestyle=_STROKES[i % len(_STROKES)], linewidth=1.65, zorder=3,
                    label=f"Pulse {i+1}")
            curves.append((tx, curve))
    ax.set_xlim(lo * period, hi * period)
    ax.margins(y=0.105)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6, steps=(1, 2, 2.5, 5, 10)))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=7))
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_minor_locator(AutoMinorLocator(5))
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(0.95)
    ax.tick_params(which="both", direction="in", top=True, right=True, colors="black",
                   labelsize=10.3, pad=4)
    ax.tick_params(which="major", length=5.2, width=0.9)
    ax.tick_params(which="minor", length=2.7, width=0.7)
    label = "Time [ns]" if sample_period_ns is not None else "Sample number"
    ax.set_xlabel(label, loc="right", fontsize=11.5, fontweight="bold", color="black")
    # Large absolute timestamps use a numeric axis offset. Keep it clear
    # of the right-aligned unit label.
    ax.xaxis.get_offset_text().set(x=0.0, horizontalalignment="left")
    ax.set_ylabel("ADC counts", loc="top", fontsize=11.5, fontweight="bold", color="black")

    if annotate and len(pairs) == 2:
        gap = (pairs[1][0] - pairs[0][0]) * period
        unit = "ns" if sample_period_ns is not None else "samples"
        decimals = 1 if gap >= 1 else 3
        pos = _label_position(curves, ax.get_xlim(), ax.get_ylim())
        ax.text(*pos, f"Δt = {gap:.{decimals}f} {unit}", ha="center", va="center",
                weight="bold", fontsize=13.2, transform=ax.transAxes, color="black")
    if legend:
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=min(4, len(ax.lines)),
                  handlelength=2.55, columnspacing=1.7, handletextpad=0.62,
                  borderaxespad=0, frameon=False, fontsize=10.0)
    return ax
