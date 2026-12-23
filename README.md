# PulseFit · Template builder and fitter

Build pulse templates from isolated ADC traces, fit overlapping signals and measure pileup separation efficiency. The Python and C++ implementations run independently and exchange templates through CSV files.

**[Jupyter manual](PulseFit-Tutorial.ipynb)** · [Offline HTML](docs/PulseFit-Tutorial.html) · [Print PDF](docs/PulseFit-Tutorial.pdf) · [C++ build guide](cpp/README.md)

| Task | Entry point | Requirements |
|---|---|---|
| Build templates and fit waveforms in Python | [Python package](pulsefit/) | Python 3.10+ standard library |
| Build templates and fit waveforms in C++ | [Library and commands](cpp/) | C++17 standard library and CMake 3.16+ to build |
| Compare both fitters | [Input traces](examples/traces/) and [reference results](tests/reference/) | Either implementation |
| Explore pileup separation | [Executed notebook](PulseFit-Tutorial.ipynb) and [simulation data](study/) | Python with notebook extras to rerun |

## Fit the same pair in either language

From the repository root, use the [overlapping trace](examples/traces/overlap.csv) and two initial time estimates. Both fits should return times near 28.2522 and 33.6430 samples.

### Python

```sh
python3 -m pulsefit examples/traces/overlap.csv --times 28,34
```

### C++

```sh
cmake -S cpp -B build/standalone -DCMAKE_BUILD_TYPE=Release
cmake --build build/standalone --parallel
./build/standalone/pulsefit-cpp --template pulsefit/data/masterSpline.csv --times 28,34 examples/traces/overlap.csv
```

To use [Eigen for vectorized waveform arithmetic](cpp/README.md#optional-eigen-support), add `-DPULSEFIT_USE_EIGEN=ON` when configuring the C++ build. The default build uses the standard library. Both builds read the same templates and return the same result format.

Omit `--times` to search automatically. To train a new template from isolated pulses, see the [notebook](PulseFit-Tutorial.ipynb) or [C++ builder example](cpp/README.md#build-a-template-and-fit-a-trace).

## Notebook and Monte Carlo study

The executed notebook is the software manual. It builds a calibration, fits independent traces and analyzes [simulated events](study/trials.csv.gz). The [efficiency table](study/efficiency.csv) gives counts and uncertainties for each setting. The HTML and PDF are renders of that notebook.

```sh
python3 -m pip install '.[notebook]'
python3 -m jupyterlab PulseFit-Tutorial.ipynb
```

## Shared calibration

Both implementations use [the 1,000 exported spline knots](pulsefit/data/masterSpline.csv) and evaluate a 50,000-point grid. [fitTemplate.root](examples/fitTemplate.root) is the original calibration, retained for reproducibility. Neither builder nor fitter requires the binary file or a ROOT installation.

To convert another `TSpline3` object, optionally install the Python file reader and export the stored coefficients once.

```sh
python3 -m pip install '.[root]'
python3 -m tools.export_spline input.root calibration.csv --key masterSpline
```

Python can also read the file directly with the same optional `uproot` package. C++ reads the portable CSV.

## Development

- Run `python3 -m unittest discover` for Python, or `(cd build/standalone && ctest --output-on-failure)` for C++. The [build guide](cpp/README.md#validation) covers cross-language checks.
- Run `python3 tools/single_file.py` to export a self-contained `dist/pulsefit.py` with the reference spline.
- To render the notebook, install the `render` extra, Pandoc and Chromium, then run `python3 tools/render_notebook.py`.

## Provenance

PulseFit adapts the 2016 algorithms by Aaron Fienberg and the sampling conventions of the module by Kim Siang Khaw. The [unaltered historical source](https://github.com/kimsiang/template-builder-and-fitter/tree/cd1b66844948f9758613be055f809f8f9785a18e/cpp/original) remains available in Git history. The supplied sources did not specify a redistribution license.
