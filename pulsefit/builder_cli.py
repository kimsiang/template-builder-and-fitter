"""Train a pulse template from one or more raw waveform CSV files."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from .builder import TemplateBuilder
from .waveforms import read_waveform


def _is_generated_template(path: Path) -> bool:
    """Recognize the marker anywhere in the CSV's leading comment block."""
    with path.open("rb") as stream:
        for line in stream:
            header = line.removeprefix(b"\xef\xbb\xbf").strip()
            if header == b"# PulseFit template":
                return True
            if header and not header.startswith(b"#"):
                break
    return False


def _training_files(inputs: list[Path], output: Path) -> list[Path]:
    """Expand directories in stable order and count each raw file just once."""
    if output.suffix.lower() != ".csv":
        raise ValueError("choose a .csv template output")
    if output.is_symlink() or (output.exists() and not output.is_file()):
        raise ValueError(f"{output}: choose a regular output file")
    existing = output.exists()
    files = []
    seen = set()
    for source in inputs:
        folder = source.is_dir()
        if folder:
            candidates = sorted(p for p in source.iterdir()
                                if p.is_file() and p.suffix.lower() == ".csv")
        else:
            candidates = [source]
        for path in candidates:
            if not path.is_file():
                raise ValueError(f"{path}: expected a waveform CSV file or directory")
            if _is_generated_template(path):
                if folder:
                    continue
                raise ValueError(f"{path}: generated template, expected a raw waveform")
            if existing and output.samefile(path):
                raise ValueError(f"{path}: template output would overwrite a waveform input")
            metadata = path.stat()
            key = (metadata.st_dev, metadata.st_ino)
            if key not in seen:
                files.append(path)
                seen.add(key)
    if not files:
        raise ValueError("no raw waveform CSV files found")
    return files


def _training_traces(paths: list[Path]):
    for path in paths:
        try:
            wave = read_waveform(path)
            start = wave.time[0]
            if any(abs((t - start) - i) > 1e-8 for i, t in enumerate(wave.time)):
                raise ValueError("training requires contiguous samples with unit spacing")
        except (ValueError, csv.Error) as exc:
            raise ValueError(f"{path}: {exc}") from exc
        yield wave.value


def builder_main(argv=None):
    """Build a template CSV and print the training summary as JSON."""
    parser = argparse.ArgumentParser(
        prog="templateBuilder", allow_abbrev=False,
        description="Build a template from isolated pulses, one waveform per CSV.",
        epilog="Use value, time,value or time,value,sigma columns. Time must advance by "
               "one sample. The builder uses ADC values and estimates baseline noise. "
               "The training summary is printed as JSON.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("inputs", nargs="+", type=Path, metavar="INPUT",
                        help="waveform CSV or directory of CSVs (nonrecursive)")
    parser.add_argument("-o", "--output", required=True, type=Path, metavar="FILE.csv",
                        help="output template CSV")
    parser.add_argument("--force", action="store_true",
                        help="replace an existing output, never a waveform input")
    group = parser.add_argument_group("training settings")
    group.add_argument("--negative", dest="negative_polarity", action="store_true",
                       help="select negative-going pulses")
    group.add_argument("--baseline-samples", type=int, default=16, help="baseline sample count")
    group.add_argument("--pre-samples", type=int, default=12, help="samples before the peak")
    group.add_argument("--post-samples", type=int, default=68, help="samples after the peak")
    group.add_argument("--phase-bins", type=int, default=10, help="subsample bins per sample")
    group.add_argument("--min-snr", type=float, default=8.0, help="minimum peak signal-to-noise ratio")
    group.add_argument("--min-height", type=float, default=0.0, help="minimum pulse height in ADC counts")
    group.add_argument("--timing", choices=("cdf", "parabolic"), default="cdf",
                       help="subsample timing method")
    group.add_argument("--clip-min", type=float, help="lower ADC clipping threshold")
    group.add_argument("--clip-max", type=float, help="upper ADC clipping threshold")

    options = vars(parser.parse_intermixed_args(argv))
    inputs = options.pop("inputs")
    output = options.pop("output")
    overwrite = options.pop("force")
    try:
        builder = TemplateBuilder(**options)
        files = _training_files(inputs, output)
        if output.exists() and not overwrite:
            raise ValueError(f"{output} already exists, use --force to replace it")
        build = builder.build(_training_traces(files))
        summary = json.dumps(build.summary(), indent=2, allow_nan=False)
        build.save(output, overwrite=overwrite)
        print(summary)
        return 0
    except (ValueError, OSError, csv.Error, OverflowError) as exc:
        parser.error(str(exc))
