# PulseFit manual

[Open the notebook](../PulseFit-Tutorial.ipynb) · [Download the PDF](https://raw.githubusercontent.com/kimsiang/template-builder-and-fitter/main/docs/PulseFit-Tutorial.pdf) · [Offline HTML](PulseFit-Tutorial.html)

The notebook is the software manual. The PDF and HTML contain the same worked examples and results. To view the HTML locally, download the raw file and open it in a browser. Figures and equations work offline.

| Print pages | Topic | Start here |
|---|---|---|
| 1–5 | Python setup, calibration, normalization and template inspection | [Python quick start](../pulsefit/README.md) |
| 6–9 | Independent waveforms, uncertainties, pileup, missing samples and real data | [Notebook](../PulseFit-Tutorial.ipynb) |
| 10–18 | Separation efficiency, false splits and independent retry checks | [Study inputs and results](../study/README.md) |
| 19–25 | C++ setup, first fit, building a template, using detector data and linking a project | [Read the C++ chapter on GitHub](cpp/README.md) |

## Run the notebook

Use Python 3.10 or later in a virtual environment. From the repository root, run the following commands and choose **Run All** in JupyterLab.

```sh
python3 -m pip install '.[notebook]'
python3 -m jupyterlab PulseFit-Tutorial.ipynb
```

The default mode reads the saved simulation trials. Each run writes a new `pulsefit-demo-*/` folder. The C++ chapter contains terminal commands and runs independently of the Python kernel.

## Update the manual

Edit the Python sections in the notebook. Edit the [C++ chapter](cpp/README.md) here and keep its page breaks as Markdown horizontal rules. The sync script replaces just the generated C++ cells and embeds the corresponding [figure](figures/cpp-pair.png). The notebook test checks that the GitHub and notebook versions agree.

The following steps are for maintainers. Install Pandoc and the Python extras first. The figure script uses Matplotlib and the C++ programs built in `build/first/`. Skip that line if the C++ example is unchanged.

```sh
python3 -m pip install '.[render,plot]'
python3 -m playwright install chromium
python3 tools/plot_cpp_demo.py build/first
python3 tools/sync_cpp_guide.py
python3 -m unittest tests.test_notebook
python3 tools/render_notebook.py
```

The renderer uses the notebook's saved outputs. Rerun and save the notebook after changing Python code. Use `--chromium /path/to/chromium` to select an existing browser executable or `--html-only` for HTML alone.

## Other plots

[Two nearby pulses](figures/pairs.svg) · [Pulse train](figures/train.svg) · [C++ fit and residuals](figures/cpp-pair.png)
