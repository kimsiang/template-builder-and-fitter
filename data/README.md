# Shared calibration and test data

Python and C++ use the same pulse shape, waveform inputs and expected fit results. Start with [overlap.csv](traces/overlap.csv), a synthetic trace containing two pulses.

| File or directory | Role |
|---|---|
| [templates/masterSpline.csv](templates/masterSpline.csv) | Portable calibration. Each of the 1,000 rows gives a knot and its cubic coefficients `x,y,b,c,d`. Both fitters sample the spline on a 50,000-point grid. |
| [templates/fitTemplate.root](templates/fitTemplate.root) | Original calibration containing the `masterSpline` object. It contains no raw waveform tree for training. |
| [traces/](traces/) | Four synthetic waveform inputs named `positive.csv`, `negative.csv`, `overlap.csv` and `gapped.csv`. Each row gives a sample number, ADC value and noise standard deviation. |
| [reference/](reference/README.md) | Fixed outputs from the original seeded fits. Each trace has a matching text file with initial guesses, fitted parameters, covariance and residuals. |
| [SHA256SUMS](SHA256SUMS) | Checksums for both calibration files. |

## Verify the data

Run these checks from the **repository root** with Python 3.10 or later. They verify calibration checksums, reconstruct the synthetic inputs in memory and compare fitted values with the saved results.

```sh
python3 -m unittest tests.test_original
python3 examples/generate_traces.py --check
python3 -m unittest tests.test_regression
```

For the calibration checksums alone, run `sha256sum -c data/SHA256SUMS` where available.

## Optional ROOT export

The portable CSV is ready to use. To reproduce it, install the optional Python reader in a virtual environment and export to a fresh filename.

```sh
python3 -m pip install '.[root]'
python3 -m tools.export_spline data/templates/fitTemplate.root exported.csv --key masterSpline
```

The exporter preserves the stored spline coefficients. To use a different calibration, change the input path and object key.

## Update older scripts

All paths below are relative to the repository root.

| Previous path | Current path |
|---|---|
| `pulsefit/data/masterSpline.csv` | `data/templates/masterSpline.csv` |
| `examples/fitTemplate.root` | `data/templates/fitTemplate.root` |
| `examples/traces/` | `data/traces/` |
| `tests/reference/` | `data/reference/` |
| `cpp/SHA256SUMS` | `data/SHA256SUMS` |
