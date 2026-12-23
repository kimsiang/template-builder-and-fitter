# PulseFit · Template builder and fitter

Build a template from isolated pulses, fit digitized waveforms and measure how often two overlapping pulses can be resolved.

**[Jupyter manual](PulseFit-Tutorial.ipynb)** · [Offline HTML](docs/PulseFit-Tutorial.html) · [Print PDF](docs/PulseFit-Tutorial.pdf) · [Original C++](cpp/original/) · [ROOT template](examples/fitTemplate.root)

| Task | Start here | Requirements |
|---|---|---|
| Build templates or fit ADC waveforms | [Python package](pulsefit/) and [notebook](PulseFit-Tutorial.ipynb) | Python 3.10+. The core uses only the standard library. |
| Examine the original algorithms and framework modules | [Unmodified 2016 sources](cpp/original/) | The full modules use the experiment framework. |
| Run the original numerical fitter or compile the original builder | [C++ build and checks](cpp/README.md) | CMake, a C++ compiler, ROOT and Eigen3 |
| Compare the two fitters on identical inputs | [Waveforms](examples/traces/) and [reference results](tests/reference/) | Each implementation can be tested independently. |
| Reproduce the pileup study | [Notebook](PulseFit-Tutorial.ipynb) and [simulation data](study/) | Python with the notebook extras |

## Start with Python

Run these commands from the repository root. The Python package and notebook work without compiling C++ or installing ROOT.

```sh
python3 -m pip install '.[notebook]'
python3 -m jupyterlab PulseFit-Tutorial.ipynb
```

The executed notebook is the software manual. It builds a calibration, fits independent traces and analyzes [simulated events](study/trials.csv.gz). The [efficiency table](study/efficiency.csv) gives counts and uncertainties for each setting. The HTML and PDF are renders of the same notebook.

## Shared calibration

[fitTemplate.root](examples/fitTemplate.root) is the original calibration file. The C++ tests read its `masterSpline` object directly. Python uses the [exported spline coefficients](pulsefit/data/masterSpline.csv) by default, so the installed package can run independently. To read a ROOT file directly from Python, install `python3 -m pip install '.[root]'`.

Run either example from the repository root to fit the same pair with initial times of 28 and 34 samples.

```sh
python3 -m pulsefit examples/traces/overlap.csv --times 28,34
python3 -m pulsefit examples/traces/overlap.csv --times 28,34 --template examples/fitTemplate.root
```

## Development

- Run `python3 -m unittest discover` for the Python tests, including the [seeded fit comparison](tests/reference/README.md) and [original file checksums](cpp/SHA256SUMS).
- Use [the C++ instructions](cpp/README.md) to run the same cases with the original fitter. Keep new code outside `cpp/original/`.
- Run `python3 tools/single_file.py` to export a self-contained `dist/pulsefit.py` with the reference spline.
- To render the executed notebook, install the `render` extra, Pandoc and Chromium, then run `python3 tools/render_notebook.py`. See `--help` for paths.

## Provenance

The Python fitter and builder adapt the 2016 implementation by Aaron Fienberg and the sampling settings of the framework module by Kim Siang Khaw. The [original source tree](cpp/original/) preserves the supplied attribution and file contents. The supplied sources did not specify a redistribution license.
