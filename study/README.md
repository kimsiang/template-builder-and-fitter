# Pileup separation study

The [notebook](../PulseFit-Tutorial.ipynb) defines the simulated waveforms, the criteria for success and the uncertainty intervals on pages 13–21. Pages 22–25 compare Python with C++/Eigen on exactly the same digitized inputs. The reference study uses simulated data.

| File | What it contains |
|---|---|
| [channel00_laser.csv](channel00_laser.csv) | Template learned from simulated calibration events |
| [trials.csv.gz](trials.csv.gz) | 50,700 injected pairs plus 3,000 isolated controls |
| [efficiency.csv](efficiency.csv) | Counts and uncertainty intervals by delay, amplitude ratio and noise |
| [false_splits.csv](false_splits.csv) | Single-pulse controls by noise level |
| [holdout.csv.gz](holdout.csv.gz) | 6,000 independent checks for the optional retry |

For equal pulses at 1.65 ADC noise, the standard search recovered 3,460 of 3,500 pairs on the tested grid above 5 ns. The retry resolved all 3,000 pairs in a separate random-delay sample. The two samples use different delay distributions. See the manual for the paired comparison and limits on interpretation.

## Python and C++ with Eigen

Each standard finder saw identical waveforms, the same per-trace noise and the same learned calibration. The native executable receives no truth fields. The driver checks event IDs, clock phase, ordering and clipping flags before comparing decisions. The 64-trace calibration gave the same clock offset to six decimals, −0.155071 sample. Both times must match within 0.50 sample (0.625 ns).

| Standard search | Pairs | Python | C++/Eigen |
|---|---:|---:|---:|
| Full scan | 50,700 | 37,533 (74.030%) | 37,538 (74.039%) |
| All settings above 5 ns | 27,300 | 22,969 (84.136%) | 22,974 (84.154%) |
| Equal pulses above 5 ns at 1.65 ADC noise | 3,500 | 3,460 (98.857%) | 3,460 (98.857%) |

The full-grid difference is +0.00986 percentage points before rounding. Python uniquely separated seven pairs and C++ twelve. Both split one of 3,000 isolated controls and failed to fit three. The overall rate weights the settings by their injected event counts.

In a separate 3,000-pair validation with uniform delays above 5 ns through 12.5 ns, the standard finders recovered 2,993 (Python) and 2,995 (C++/Eigen). The optional retry recovered all 3,000 in each. This sample covers equal amplitudes at 1.65 ADC noise. It does not establish universal efficiency.

### Fitting speed

| Workload | Traces per round | Python µs/trace | C++/Eigen µs/trace | Median paired speedup |
|---|---:|---:|---:|---:|
| Overlapping pairs | 1,014 | 29,850.7 | 188.0 | 149.7× |
| Isolated pulses | 300 | 10,773.1 | 74.1 | 146.8× |

The [timing script](timing.py) samples every 50th pair within each setting and every tenth control per noise level, starting at event zero. Both implementations warm up on 32 traces. Each round uses the same shuffled inputs. The driver alternates the first implementation across eight rounds. It checks accepted hit counts and times the single-worker loop with monotonic clocks. All 128-sample records are in memory. Timing covers automatic pulse finding, fitting and counting the accepted hits. It excludes the optional retry, file I/O, process startup, template loading, input generation and truth scoring.

Absolute times are medians over rounds. Speedup is the median of within-round Python time divided by C++ time. The machine and shared load affect these timings. For a separate test isolating Eigen within C++, use the [native benchmark](../cpp/README.md#compare-fit-speed).

| Results | Contents |
|---|---|
| [Paired grid](eigen/paired.csv) | Counts by setting, decisions unique to each finder, differences in multiplicity and status. Single rows count false splits. |
| [C++ trials](eigen/trials.csv.gz) and [holdout](eigen/holdout.csv.gz) | Event-level results with the same schema as Python |
| [Run metadata](eigen/comparison.json) | Build, offsets, waveform hashes and holdout counts in standard, retry and changed order |
| [Round times](eigen/timing.csv) and [machine details](eigen/timing.json) | Raw batch nanoseconds, input hashes, build versions and CPU affinity |

## Repeat the C++ comparison

From the repository root, configure CMake with Eigen 3 headers and a C++17 compiler. Use a new output directory. With a multi-configuration generator, build with `--config Release` and select the executable under `Release/`.

```sh
cmake -S cpp -B build/paired -DCMAKE_BUILD_TYPE=Release -DPULSEFIT_USE_EIGEN=ON
cmake --build build/paired --target pulsefit_replay pulsefit-cpp --parallel 4
python3 -m study.compare build/paired/pulsefit_replay build/results
python3 -m study.timing build/paired/pulsefit_replay build/results
python3 -m study.inspect_pair build/paired/pulsefit-cpp
```

Pass `-DEIGEN3_INCLUDE_DIR=/path/to/eigen3` if necessary. For a pinned run on Linux, append `--cpu N` to the timing command using an available logical CPU. The archived run used CPU 8. The [replay driver](compare.py) regenerates the ADC values and applies the same scoring functions to the native fits. Floating-point reductions can change individual iterative fits. The last command demonstrates sensitivity to summation order on event 86 at 5.25 ns, equal amplitudes and 1.65 ADC noise.

## Reproduce the Python results

Run the notebook from the repository root to verify the stored events and reconstruct the summary tables. To generate independent copies of both event files using the original settings, use fresh output paths.

```sh
mkdir -p build/study
python3 -m study.run study/channel00_laser.csv build/study/trials.csv.gz -j 4
python3 -m study.run study/channel00_laser.csv build/study/holdout.csv.gz -j 4 --check
```

The [event generator](experiment.py) defines the grid, noise and random seeds. The [analysis routines](analysis.py) score each fit. Compare the decompressed CSV content because gzip headers can differ between runs.
