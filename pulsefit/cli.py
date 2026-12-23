"""Command-line interface for the stand-alone Python fitter."""
import argparse
import csv
import json
import sys
from pathlib import Path

from .core import TemplateFitter
from .builder_cli import builder_main
from .plotting import _plot_limits, plot_fit
from .finder import FinderOptions
from .waveforms import demo_trace, read_waveform


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv[:1] == ["build"]:
        return builder_main(argv[1:])
    # argparse otherwise treats a comma-separated list with a negative
    # first seed as an unknown option (e.g. --times -8,-3).
    for i in reversed(range(len(argv) - 1)):
        if argv[i] == "--times" and argv[i + 1].startswith("-") and "," in argv[i + 1]:
            argv[i:i + 2] = ["--times=" + argv[i + 1]]
    parser = argparse.ArgumentParser(
        prog="pulsefit", allow_abbrev=False,
        description="Fit a waveform with masterSpline or a custom template and return JSON.",
        epilog="For template creation run the build subcommand with --help. Exit codes: 0 accepted, 1 rejected or failed fit, 2 invalid input.",
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("trace", nargs="?", help="CSV waveform, or - for stdin")
    source.add_argument("--demo", action="store_true", help="run the embedded two-pulse example")
    parser.add_argument("--template", help="template CSV or ROOT file (default bundled masterSpline)")
    parser.add_argument("--key", help="TSpline3 key in a ROOT file (default masterSpline)")
    parser.add_argument("--noise", type=float, help="common sigma if CSV omits sigma (default 1)")
    parser.add_argument("--times", help="seed sample coordinates, e.g. 28,34 (default automatic search)")
    parser.add_argument("--iterations", type=int, default=200, help="maximum time updates (default 200)")
    parser.add_argument("--accuracy", type=float, default=1e-4, help="timing tolerance (default 0.0001)")
    parser.add_argument("--diagnostics", action="store_true", help="add model, normalized residuals and covariance")
    parser.add_argument("--plot", metavar="FILE", help="save fitted pulses as .pdf, .svg or .png")
    parser.add_argument("--sample-period-ns", type=float, help="convert the plot to ns, keeping input and JSON times in samples")
    parser.add_argument("--window", type=float, nargs=2, metavar=("START", "END"), help="plot window in samples")
    group = parser.add_argument_group("automatic search")
    group.add_argument("--negative", dest="negative_polarity", action="store_true", default=None,
                       help="look for downward pulses")
    for name, help_text in (
        ("peak_cutoff", "absolute raw ADC threshold"), ("residual_cutoff", "residual threshold in ADC"),
        ("scale_cutoff", "minimum absolute scale"), ("ratio_cutoff", "minimum scale ratio to main pulse"),
        ("wiggle_room", "timing tolerance near primary peak"), ("dead_time", "minimum separation in samples"),
        ("max_pulses", "maximum number of pulses including primary"),
    ):
        default = getattr(FinderOptions(), name)
        group.add_argument("--" + name.replace("_", "-"), type=type(default), help=f"{help_text} (default {default})")

    args = parser.parse_args(argv)
    try:
        if (args.window is not None or args.sample_period_ns is not None) and not args.plot:
            raise ValueError("--window and --sample-period-ns require --plot")
        if args.plot is not None:
            dest = Path(args.plot)
            if dest.suffix.lower() not in {".pdf", ".png", ".svg"}:
                raise ValueError("plot filename must end in .pdf, .png or .svg")
            if dest.exists() and not dest.is_file():
                raise ValueError("choose a regular plot output file")
            for src in (None if args.trace == "-" else args.trace, args.template):
                if src and dest.exists() and dest.samefile(src):
                    raise ValueError("plot output must differ from the input files")
        if args.template == "" or args.key == "":
            raise ValueError("template path and ROOT key cannot be empty")
        if args.key is not None and not (args.template and args.template.lower().endswith(".root")):
            raise ValueError("--key requires a ROOT template")
        if args.demo and args.noise is not None:
            raise ValueError("demo already specifies the sample noise")
        if args.iterations < 1:
            raise ValueError("--iterations must be positive")
        kwargs = dict(accuracy=args.accuracy, max_iterations=args.iterations)
        fitter = (TemplateFitter.from_file(args.template, key=args.key or "masterSpline", **kwargs)
                  if args.template else TemplateFitter(**kwargs))
        trace = (demo_trace() if args.demo else
                 read_waveform(sys.stdin if args.trace == "-" else args.trace, noise=args.noise))
        if args.plot:
            _plot_limits(trace, args.sample_period_ns, args.window)
        settings = {name: getattr(args, name) for name in FinderOptions.__dataclass_fields__
                    if getattr(args, name) is not None}
        guesses = None if args.times is None else [float(t) for t in args.times.split(",")]
        result = trace.fit(fitter, guesses, options=FinderOptions(**settings) if settings else None)
        if args.plot and result.converged:
            ax = plot_fit(fitter, trace, result, sample_period_ns=args.sample_period_ns,
                          window=args.window)
            from matplotlib.pyplot import close
            try:
                ax.figure.savefig(args.plot, dpi=360, facecolor="white", bbox_inches="tight")
            finally:
                close(ax.figure)
        print(json.dumps(result.as_dict(diagnostics=args.diagnostics), indent=2, allow_nan=False))
        return 0 if result.converged else 1
    except (ValueError, OSError, ImportError, csv.Error, OverflowError) as exc:
        parser.error(str(exc))
