# PulseFit for Python

Build a template from isolated pulses, fit raw ADC waveforms and measure how often the automatic search resolves two overlapping signals. The builder and fitter use the Python 3.10+ standard library.

**[Open the notebook](PulseFit-Tutorial.ipynb)** · [Offline HTML](docs/PulseFit-Tutorial.html) · [Print PDF](docs/PulseFit-Tutorial.pdf)

The executed notebook is the software manual. Both static formats are renders of that notebook. From the project root, run

```sh
python3 -m pip install '.[notebook]'
python3 -m jupyterlab PulseFit-Tutorial.ipynb
```

The notebook rebuilds a calibration, fits a held-out pair, and analyzes the saved [Monte Carlo events](study/trials.csv.gz). For per-setting counts and uncertainties, see [efficiency.csv](study/efficiency.csv). These are synthetic tests of one pulse finder, shape and set of cuts. See the notebook for the selection, controls, rerun instructions and limitations.

## Development

- Run `python3 -m unittest discover` for the tests, including the [seeded fit regression](tests/reference/README.md).
- Run `python3 tools/single_file.py` to export a self-contained `dist/pulsefit.py` with the reference spline.
- To render the executed notebook, install the `render` extra, Pandoc and Chromium, then run `python3 tools/render_notebook.py`. See `--help` for paths.

The numerical fitter and builder adapt the 2016 implementation by Aaron Fienberg and the sampling settings of the framework module by Kim Siang Khaw. The supplied sources did not specify a redistribution license.
