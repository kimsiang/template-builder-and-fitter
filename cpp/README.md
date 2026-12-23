# PulseFit for C++17

The [template builder](include/pulsefit/TemplateBuilder.hpp), [seeded fitter](include/pulsefit/TemplateFitter.hpp) and [automatic search](include/pulsefit/PulseFinder.hpp) accept standard C++ vectors. The two command-line programs read waveform CSV files. The default build uses only the C++ standard library. You can enable Eigen for the waveform calculations.

## Build

Use CMake 3.16+ and a C++17 compiler with filesystem support. Run these commands from the repository root in a fresh build directory.

```sh
cmake -S cpp -B build/standalone -DCMAKE_BUILD_TYPE=Release
cmake --build build/standalone --parallel
(cd build/standalone && ctest --output-on-failure)
./build/standalone/pulsefit-cpp --template pulsefit/data/masterSpline.csv examples/traces/overlap.csv
```

With a multi-configuration generator, build with `--config Release`, use `ctest -C Release` and look for the executables under `Release/`. The `-cpp` suffix keeps these commands distinct from the installed Python commands.

The [portable calibration](../pulsefit/data/masterSpline.csv) contains cubic coefficients, with one row per knot. Its location lets the Python wheel include the same file. C++ reads the CSV directly. If you copy only `cpp/`, the library, commands and self-contained tests still build. Supply your own template and traces or copy the shared example data separately.

## Optional Eigen support

Configure a separate Release build to use Eigen. CMake accepts an installed `Eigen3::Eigen` target or the directory containing `Eigen/Core`. If the headers are outside the normal search path, append `-DEIGEN3_INCLUDE_DIR=/path/to/eigen3` to the first command.

```sh
cmake -S cpp -B build/eigen -DCMAKE_BUILD_TYPE=Release -DPULSEFIT_USE_EIGEN=ON
cmake --build build/eigen --parallel
(cd build/eigen && ctest --output-on-failure)
```

Eigen maps the existing sample buffers for dot products, model evaluation and residuals. Both builds share the small linear solves, curvature checks, pulse selection and public API. Vectorized sums can differ slightly in the last digits. Eigen is only needed to compile the enabled build. Programs that link the installed library use the same standard C++ headers as before.

If you request Eigen and CMake cannot locate it, configuration stops with an error. Use `-DPULSEFIT_USE_EIGEN=OFF` to return to the standard build. This setting has no effect on Python.

## Build a template and fit a trace

Use one waveform per file. The column layouts are `value`, `time,value` and `time,value,sigma`. Headers are optional. Times are sample coordinates. Sigma is a positive standard deviation in ADC counts. Both the builder and the automatic search require consecutive samples.

The following example uses negative pulses. Put isolated traces from one channel in `calibration/` and an independent trace in `raw/overlap.csv`. The [notebook](../PulseFit-Tutorial.ipynb) generates this layout. To generate a demonstration set with the Python standard library, run `python3 -m examples.calibration_data demo`, then use `demo/calibration/` and `demo/raw/overlap.csv` as the two input paths.

```sh
./build/standalone/templateBuilder-cpp calibration/ --negative --clip-min -1000 -o shape.csv
./build/standalone/pulsefit-cpp raw/overlap.csv --template shape.csv --negative \
    --peak-cutoff -100 --residual-cutoff 20 --max-pulses 4 --diagnostics
```

The builder writes a positive, peak-aligned template with unit area in sample coordinates. Its JSON summary records the accepted traces, rejection counts, alignment phases and noise estimate. Use `--timing cdf` for arrivals distributed uniformly across a sample clock, or `--timing parabolic` for synchronized pulses. Inspect the phase counts before using a calibration. The builder ignores generated templates during directory scans and protects input waveforms from overwrite.

The finder fits a common pedestal, signed scales and times. Set `--peak-cutoff` in **absolute ADC counts** for the chosen polarity and baseline. The example thresholds are specific to the demonstration traces. A negative pulse has a negative fitted scale. Inspect `converged` and `status` before reading results. With `--diagnostics`, JSON includes model samples, weighted residuals and the covariance ordered by times, scales and pedestal.

To fit a known multiplicity, pass `--times 28,34` in the input time coordinates. This bypasses the automatic search and permits missing samples. For instance, the [gapped waveform](../examples/traces/gapped.csv) uses `--times 32`. Use `--help` on either program for all options.

## Use the library

```sh
cmake --install build/standalone --prefix "$PWD/build/install"
```

Point a downstream project's `CMAKE_PREFIX_PATH` to the install prefix. Alternatively, use `add_subdirectory(path/to/cpp)` in the parent project. The target is `PulseFit::PulseFit` in both cases.

```cmake
find_package(PulseFit CONFIG REQUIRED)
target_link_libraries(my_analysis PRIVATE PulseFit::PulseFit)
```

See the [in-memory example](examples/fit.cpp). A caller can also pass calibration traces directly to the builder and initialize a fitter without writing intermediate files.

```cpp
#include <pulsefit/TemplateBuilder.hpp>
#include <pulsefit/PulseFinder.hpp>

// training holds one std::vector<double> per isolated positive pulse.
// adc is a separate waveform. Set the threshold for your electronics.
auto built = pulsefit::buildTemplate(training);
const auto& shape = built.shape;
pulsefit::TemplateFitter fitter(shape.values, shape.tMin, shape.tMax);
pulsefit::FinderOptions cuts;
cuts.peakCutoff = 250.0;
auto result = pulsefit::findPulses(fitter, adc, cuts, 1.65);
```

Create one fitter per worker. The fitter caches the most recent covariance and residuals. Copy diagnostics before reuse. A caller that processes several detector channels chooses the appropriate template for each trace.

## Validation

The default tests run in C++ alone. The [seeded comparison](tests/test_regression.cpp) checks fitted values, the covariance matrix and residuals against [fixed historical results](../tests/reference/README.md) for four waveforms. Those fits use known starting times. The [pileup study](../PulseFit-Tutorial.ipynb) measures automatic search efficiency in Python separately. The optional single-pulse retry in that study is a Python feature.

For additional command-line and template exchange checks, enable Python 3.10+ explicitly. These tests use only its standard library. Each fitter reads the other builder's template and processes the same held-out pair.

```sh
cmake -S cpp -B build/standalone -DPULSEFIT_PYTHON_TESTS=ON
cmake --build build/standalone --parallel
(cd build/standalone && ctest --output-on-failure)
```

## Compare fit speed

With both Release builds above, run the following from the repository root.

```sh
cmake --build build/standalone --target fit_benchmark
cmake --build build/eigen --target fit_benchmark
python3 cpp/benchmarks/compare.py build/standalone/fit_benchmark build/eigen/fit_benchmark
```

The [C++ benchmark](benchmarks/fit.cpp) pre-generates 64 synthetic traces per case, each with 128 samples and a different arrival phase. It checks recovery before timing. It measures seeded fits for one, two and four pulses and an automatic search on the same two-pulse traces. File input, pulse generation and initialization are outside the timed loop.

The [comparison script](benchmarks/compare.py) alternates build order for eight rounds of 8,192 traces per case, checks result checksums and reports median nanoseconds per trace. The speedup is standard time divided by Eigen time. Values above 1 favor Eigen. Use `--rounds` and `--traces` to change the run length. To measure one executable without Python, run `./build/eigen/fit_benchmark pulsefit/data/masterSpline.csv 8192`.
