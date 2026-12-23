# First steps with PulseFit in C++

Fit two pulses in a supplied waveform, then build a template from 200 isolated pulses and test it on a separate trace. All commands run in a terminal. You can complete the tutorial with a C++17 compiler and CMake alone.

A **pulse island** is a short record of digitized samples. It can contain several hits. The **template** describes the shape of one isolated pulse measured by the same sensor and readout.

### 1. Get the files and check your tools

On the repository page, select **Code → Download ZIP** and extract it, or clone the repository with Git. Open a terminal in the extracted folder. You should see `cpp/`, `data/` and `README.md`. Run every example from this folder.

```sh
cmake --version
c++ --version
```

Use CMake 3.16 or newer and a compiler with C++17 filesystem support. On Ubuntu or Debian, install `build-essential` and `cmake`. On macOS, install the command line tools with `xcode-select --install` and install CMake separately. On Windows, you can follow the Linux commands in a WSL terminal.

### 2. Build and test

```sh
cmake -S cpp -B build/first -DCMAKE_BUILD_TYPE=Release
cmake --build build/first --config Release --parallel 4
cd build/first
ctest -C Release --output-on-failure
cd ../..
```

The first command prepares a local build in `build/first/`. The second compiles the programs. Look for **100% tests passed, 0 tests failed out of 8** in a full checkout with the default settings. The final command returns you to the repository root.

| Program in `build/first/` | What it does |
|---|---|
| `pulsefit-cpp` | Finds and fits pulses in one waveform. |
| `pulsefit_demo_data` | Creates synthetic calibration and test data. |
| `templateBuilder-cpp` | Learns a reusable waveform from isolated pulses. |
| `pulsefit_example` | Shows how to call the library in memory. |

If your build creates a `Release/` subfolder, insert `Release/` before each executable name. You can run these programs from the repository root without a system-wide install.

### Choose a starting point

For a first fit, continue with step 3. To make a calibration, work through steps 4–6. To link the library to an existing C++ application, go to step 7.

---

## 3. Fit the supplied waveform

Start with two files from `data/`. The template describes one pulse. The trace contains 128 simulated ADC samples with two overlapping upward pulses. Leave the number of pulses unspecified so the finder has to decide how many are present.

```sh
./build/first/pulsefit-cpp --template data/templates/masterSpline.csv \
  data/traces/overlap.csv
```

A backslash at the end of a shell line continues the command. If typing everything on one line, omit the backslash. The program prints JSON. Compare your output with this example, rounded for readability.

```json
{
  "status": "ok",
  "converged": true,
  "iterations": 4,
  "times": [28.2522, 33.6430],
  "scales": [1604.08, 624.00],
  "pedestal": 125.1034,
  "ndof": 123,
  "reduced_chi2": 1.1504
}
```

### Read the result

Check `converged` and `status` first. The model shifts and scales a copy of the template for each pulse and adds one shared baseline.

- **Times** locate the template origin in sample coordinates. Keep each time paired with its scale. The finder can discover the larger pulse first, even if it arrived later.
- **Scales** multiply the template. Their units depend on its normalization. The supplied spline preserves its original normalization.
- **Pedestal** is the fitted baseline in ADC counts. Two times, two scales and one pedestal leave 128 − 5 = 123 degrees of freedom.
- **Reduced χ²** measures the sum of squared residuals in noise units divided by `ndof`. A value near one is plausible when the model and noise estimate are appropriate.

For $K$ pulses there are $2K+1$ parameters. At each trial set of times, the fitter solves for the scales and pedestal by weighted least squares. Only the times need nonlinear updates.

### Inspect a fit in more detail

Add `--diagnostics` to print the fitted `model`, the `weighted_residuals` and the `covariance` matrix. Its parameters are all times first, then all scales, then the pedestal. For two pulses, this is a 5 × 5 matrix.

### Convert the separation to time

The absolute difference is **5.391 samples**. For an 800 MS/s digitizer, one sample spans 1.25 ns, giving **6.74 ns**. Use the sampling period of your own digitizer when converting a measured trace.

---

## 4. Build a template from isolated pulses

Now switch to a different synthetic channel with downward pulses and a 120 ADC baseline. Make a fresh dataset with the C++ generator.

```sh
./build/first/pulsefit_demo_data build/demo
```

The generator refuses to reuse an existing directory. To repeat the exercise, choose a fresh name and use it in all the following commands.

| Path inside `build/demo/` | Purpose |
|---|---|
| `calibration/` | 200 isolated pulses with different arrival phases. |
| `raw/single.csv` | An independent check for false splitting. |
| `raw/overlap.csv` | A separate pair injected at 34.35 and 39.55 samples. |

### Train on the calibration folder alone

```sh
./build/first/templateBuilder-cpp build/demo/calibration \
  --negative --clip-min -1000 -o build/demo/shape.csv
```

`--negative` tells the builder to align dips. Here `--clip-min -1000` rejects traces with any sample at or below −1000 ADC. Replace that limit with the actual clipping level when you switch to detector data. The output path follows `-o`.

The builder subtracts the baseline and divides each pulse by its area. It groups peaks by their position between clock ticks, averages each group, offsets the means by their phase and interpolates them with a cubic spline. Open `build/demo/shape.csv` to see the resulting positive template. The same file can be used in C++ or Python.

### Check the calibration before using it

- **Acceptance** should be 200 of 200, with an empty `rejected` object.
- **Phase coverage** should be 20 entries in each of ten `phase_counts` bins. The default `cdf` timing method assumes arrivals are uniform within one sample period. The method assigns ranks, so balanced bins alone cannot verify that assumption. Use `--timing parabolic` for synchronized pulses.
- **Normalization** should give `area` equal to 1 and `points` equal to 8001. The template covers −12 to +68 samples relative to its peak. Its fitted scale is the signed area in ADC counts × samples.

### Check a single pulse first

```sh
./build/first/pulsefit-cpp build/demo/raw/single.csv \
  --template build/demo/shape.csv --negative \
  --peak-cutoff -100 --residual-cutoff 20 --max-pulses 4
```

Expect one pulse near **35.19 samples**. If the finder splits a known single pulse, examine the residuals and thresholds before analyzing pairs.

---

## 5. Resolve the independent pair

Use the new calibration and search downward. The trace must dip below −100 ADC. A second candidate needs a residual excursion above 20 ADC in the pulse direction. Four is an upper limit on the pulse count.

```sh
./build/first/pulsefit-cpp build/demo/raw/overlap.csv \
  --template build/demo/shape.csv --negative \
  --peak-cutoff -100 --residual-cutoff 20 --max-pulses 4 \
  --diagnostics > build/demo/fit.json
```

Open `build/demo/fit.json`. The shell saved the result there. Both scales are negative because the template is positive and the pulses point downward.

![Two downward pulses with separate dashed and dotted fits, their sum and residuals](../figures/cpp-pair.png)

The black curve is the fit to the synthetic ADC samples. Each colored curve shows one component on the same pedestal. The lower panel shows **pull = (data − model) / σ**. The shaded band spans one noise standard deviation on either side of zero.

| Quantity | Injected | Fitted |
|---|---:|---:|
| First time (samples) | 34.35 | 34.260 |
| Second time (samples) | 39.55 | 39.469 |
| Separation (samples) | 5.20 | 5.209 |
| Pedestal (ADC counts) | 120 | 119.83 |

Both times shift earlier by about 0.09 sample. Most of the common shift cancels in the separation. Calibrate the template time origin before using absolute times. This single pair checks the workflow. Measuring separation efficiency requires many independent pairs.

---

## 6. Use your own waveforms

Save one waveform per CSV file. For each channel, put clean isolated pulses in one folder and traces for analysis in a separate folder. Keep the same sampling interval, electronics settings and pulse polarity in both sets.

Build separate beam and laser templates for each SiPM. Save the CSV and calibration summary with the channel, source, gain and run range. You can keep this index in a database or a directory. Pass the matching CSV to `--template`.

Check the shape assumption on independent single pulses. Compare the mean pulls in low and high amplitude bins. If the leading edge or tail changes with amplitude, investigate saturation or a mismatched calibration before counting extra pulses.

### Prepare the input

The header is optional. The header and first three samples of the demo pair illustrate the three-column format.

```csv
time,value,sigma
0,120,1.65
1,123,1.65
2,118,1.65
```

| Columns | How the fitter interprets them |
|---|---|
| `value` | Raw ADC counts with sample indices starting at zero. |
| `time,value` | Explicit sample coordinates and ADC counts. |
| `time,value,sigma` | Adds a positive noise standard deviation per sample in ADC counts. |

Without a sigma column, supply the baseline noise with `--noise 1.65`, for example. The default is 1 ADC count. Choose either a sigma column or `--noise`. Use strictly increasing coordinates in sample units. For calibration and automatic detection the step must be one sample. Convert nanoseconds to samples by dividing each time by the sampling period in nanoseconds.

### Choose a fitting mode

**Automatic search** needs consecutive samples. Use the commands in steps 4 and 5 with your own paths and thresholds. Omit `--negative` for upward pulses. Set `--peak-cutoff` in raw ADC counts. To require an excursion of more than 80 counts above a baseline of 120, set the cutoff to 200.

**Seeded fitting** works with a known pulse count or missing samples. The following trace has gaps near its peak. Keep the original time coordinates and give the fitter one initial guess.

```sh
./build/first/pulsefit-cpp --template data/templates/masterSpline.csv \
  --times 32 data/traces/gapped.csv
```

Expect a fitted time near **32.300 samples**. For two pulses give two guesses, such as `--times 28,34`. This fixes the pulse count while allowing the times to move. Omit all automatic search options, including `--negative`, with `--times`. The fitted scales can have either sign.

---

## 7. Call the library from your analysis

The program in `cpp/examples/fit.cpp` makes a noiseless pair in memory. It reads the template once and fits a vector of samples. Run it first.

```sh
./build/first/pulsefit_example data/templates/masterSpline.csv
```

Expect times of **28.25** and **33.65** samples, scales of **1600** and **630**, and a pedestal of **125** ADC counts. This example has no added noise, so its reduced χ² is close to zero.

### Build a separate application

Install under the local build folder, then compile the example as a separate project. This tests the same setup you can use in your own analysis.

```sh
cmake --install build/first --config Release --prefix "$PWD/build/install"
cmake -S cpp/examples -B build/app -DCMAKE_PREFIX_PATH="$PWD/build/install"
cmake --build build/app --config Release
./build/app/my_fit data/templates/masterSpline.csv
```

The two programs should print the same results. Copy `fit.cpp` and `CMakeLists.txt` from `cpp/examples/` into a new project directory. Its CMake file finds the installed library and links your application.

```cmake
cmake_minimum_required(VERSION 3.16)
project(MyPulseAnalysis LANGUAGES CXX)

find_package(PulseFit 1 CONFIG REQUIRED)
add_executable(my_fit fit.cpp)
target_link_libraries(my_fit PRIVATE PulseFit::PulseFit)
```

### Replace the simulated samples

Replace the loop that fills `trace` with your ADC samples. Supply the noise in `sigma`. Keep the call to `fitter.fit` if you know the pulse count. For an unknown count, replace the line that defines `fit` with the following lines for upward pulses on a 120 ADC baseline.

```cpp
pulsefit::FinderOptions cuts;
cuts.peakCutoff = 200.0;
const auto fit = pulsefit::findPulses(fitter, trace, cuts, sigma);
```

Check `fit.converged` before using the results. Reuse one fitter per worker and channel template. Copy the covariance before processing the next trace.

For negative signals set `cuts.negativePolarity = true` and select the appropriate raw threshold. In the C++ result, `fit.chi2` is already divided by the number of degrees of freedom.

---

## 8. Troubleshoot a first run

### Build and input problems

| What you see | What to check |
|---|---|
| CMake cannot find `cpp` | Start in the repository root. If you are in `cpp/`, go up one level. |
| Executable missing | Check the build log and look under `build/first/Release/` for a multi-configuration build. |
| Template file cannot open | Pass the CSV file after `--template`. Use the full checkout for the supplied examples. |
| No usable training pulses | Check polarity, clipping and the window. Defaults use 16 baseline samples and a window from 12 samples before to 68 after the peak. |
| Output already exists | Choose a new output path. Keep training inputs separate from template outputs. |

### Fit problems

The fitter exits with code **0** for a converged fit, **1** for an unsuccessful fit and **2** for a command or input error. Check the JSON `status` or the terminal error message before using any numbers.

| Status or symptom | Next check |
|---|---|
| `below_peak_cutoff` | Compare the raw maximum or minimum with the threshold and confirm the polarity. |
| `peak_near_edge` | Record more samples before and after the pulse. |
| `no_accepted_fit` | Check the shape, time units, polarity and scale cut. Try a known single pulse first. |
| Only one pulse found | Inspect `weighted_residuals`. The default minimum separation is three samples. Test cuts on independent singles and pairs. |

Get the complete list of settings from the programs themselves.

```sh
./build/first/pulsefit-cpp --help
./build/first/templateBuilder-cpp --help
```

### Optional acceleration

The default build uses standard C++17. With Eigen headers available, configure a separate build to enable vectorized waveform calculations.

```sh
cmake -S cpp -B build/eigen -DCMAKE_BUILD_TYPE=Release -DPULSEFIT_USE_EIGEN=ON
cmake --build build/eigen --config Release --parallel 4
```
