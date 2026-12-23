# PulseFit for Python

Use Python 3.10 or later. Run the examples from the **repository root**, one level above this directory. The builder and fitter use the standard library.

[Open the Jupyter manual](../PulseFit-Tutorial.ipynb) · [Read offline](../docs/PulseFit-Tutorial.html) · [Print PDF](../docs/PulseFit-Tutorial.pdf)

The [method guide](../docs/method.md) shows how ten phase groups sample one pulse shape, explains the fit parameters and checks a two-pulse solution.

## Fit a pair before installing

```sh
python3 -m pulsefit data/traces/overlap.csv --times 28,34
```

The two numbers are initial guesses in samples. Check that the JSON reports `"converged": true` and times near **28.2522** and **33.6430**. Omit `--times` to let the finder search for pulses automatically. Add `--diagnostics` for the fitted waveform, weighted residuals and covariance.

The equivalent library call gives the separation directly.

```python
import pulsefit as pf

trace = pf.read_waveform("data/traces/overlap.csv")
fit = trace.fit(pf.TemplateFitter(), guesses=[28, 34])
if not fit.converged:
    raise RuntimeError(fit.status)

first, second = sorted(fit.times)
print(f"Separation = {second - first:.4f} samples")
```

Multiply the separation by your sampling period to convert it to time.

## Build a template and use it on a new trace

In an active virtual environment, install the two commands. Generate a fresh set of synthetic waveforms and train on the isolated pulses in `calibration/`. Keep `raw/` for the independent fit.

```sh
python3 -m pip install .
python3 -m examples.calibration_data build/python-demo
templateBuilder build/python-demo/calibration --negative --clip-min -1000 -o build/python-demo/shape.csv
pulsefit build/python-demo/raw/overlap.csv --template build/python-demo/shape.csv --negative \
    --peak-cutoff -100 --residual-cutoff 20 --max-pulses 4
```

Expect 400 accepted pulses and three rejections. The fit should recover two negative pulses about **5.20 samples** apart. Choose a fresh output folder if you repeat the exercise.

For your own data, use one CSV per trace with `value`, `time,value` or `time,value,sigma` columns. The builder and automatic search require consecutive sample numbers. For missing samples, preserve the time column and supply `--times`. Adjust thresholds to your pedestal and noise. The peak cutoff is an absolute ADC level.

See the [manual](../PulseFit-Tutorial.ipynb) for plots, quality checks and the pileup study. The [shared data guide](../data/README.md) describes the supplied calibration and test traces.

## Export a single Python file

From the repository root, run `python3 tools/single_file.py`. Copy the generated `dist/pulsefit.py` to another directory to use the standard-library fitter and its embedded reference calibration there.
