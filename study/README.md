# Pileup separation study

The [notebook](../PulseFit-Tutorial.ipynb) defines the simulated waveforms, the criteria for success and the uncertainty intervals on pages 13–21. The study runs the **Python** finder. The C++ tutorial provides a separate check on a single pair.

| File | What it contains |
|---|---|
| [channel00_laser.csv](channel00_laser.csv) | Template learned from simulated calibration events |
| [trials.csv.gz](trials.csv.gz) | 50,700 injected pairs plus 3,000 isolated controls |
| [efficiency.csv](efficiency.csv) | Counts and uncertainty intervals by delay, amplitude ratio and noise |
| [false_splits.csv](false_splits.csv) | Single-pulse controls by noise level |
| [holdout.csv.gz](holdout.csv.gz) | 6,000 independent checks for the optional retry |

For equal pulses at 1.65 ADC noise, the standard search recovered 3,460 of 3,500 pairs on the tested grid above 5 ns. The retry resolved all 3,000 pairs in a separate random-delay sample. The two samples use different delay distributions. See the manual for the paired comparison and limits on interpretation.

## Reproduce the results

Run the notebook from the repository root to verify the stored events and reconstruct the summary tables. To generate independent copies of both event files using the original settings, use fresh output paths.

```sh
mkdir -p build/study
python3 -m study.run study/channel00_laser.csv build/study/trials.csv.gz -j 4
python3 -m study.run study/channel00_laser.csv build/study/holdout.csv.gz -j 4 --check
```

The [event generator](experiment.py) defines the grid, noise and random seeds. The [analysis routines](analysis.py) score each fit. Compare the decompressed CSV content because gzip headers can differ between runs.
