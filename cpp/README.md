# PulseFit for C++17

**[First time using PulseFit? Start with the C++ walkthrough.](../docs/cpp/README.md)** It takes you from a clean checkout to fitting your own CSV waveform. The native demo generates its own calibration and test data. Python, ROOT and Eigen are optional.

| Task | Source |
|---|---|
| Generate a synthetic dataset | [make_demo.cpp](examples/make_demo.cpp) |
| Build and inspect a calibration | [Builder command](cli/build.cpp) · [TemplateBuilder.hpp](include/pulsefit/TemplateBuilder.hpp) |
| Fit a waveform | [Fitter command](cli/main.cpp) · [In-memory example](examples/fit.cpp) |
| Use PulseFit in another project | [Minimal CMake project](examples/CMakeLists.txt) · [Library instructions](#use-the-library) |
| Test or benchmark the library | [Validation](#validation) · [Fit speed](#compare-fit-speed) |

The [template builder](include/pulsefit/TemplateBuilder.hpp), [seeded fitter](include/pulsefit/TemplateFitter.hpp) and [automatic search](include/pulsefit/PulseFinder.hpp) accept standard C++ vectors. The two command-line programs read waveform CSV files. The default build uses only the C++ standard library. You can enable Eigen for the waveform calculations.

The [method guide](../docs/method.md) shows how ten phase groups sample one pulse shape, explains the fit parameters and checks a two-pulse solution.

## Build

Use CMake 3.16+ and a C++17 compiler with filesystem support. Run these commands from the repository root in a fresh build directory.

```sh
cmake -S cpp -B build/first -DCMAKE_BUILD_TYPE=Release
cmake --build build/first --parallel
(cd build/first && ctest --output-on-failure)
./build/first/pulsefit-cpp --template data/templates/masterSpline.csv data/traces/overlap.csv
```

With a multi-configuration generator, build with `--config Release`, use `ctest -C Release` and look for the executables under `Release/`. The `-cpp` suffix keeps these commands distinct from the installed Python commands.

The [portable calibration](../data/templates/masterSpline.csv) contains cubic coefficients, with one row per knot. The Python wheel packages the same CSV that C++ reads directly. If you copy only `cpp/`, the library, commands and self-contained tests still build. Supply your own template and traces or copy the shared example data separately.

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

From the repository root, choose a fresh output folder. Training uses only the isolated pulses. The [walkthrough](../docs/cpp/README.md) explains the cuts, expected numbers, waveform format and common errors.

```sh
./build/first/pulsefit_demo_data build/demo
./build/first/templateBuilder-cpp build/demo/calibration \
  --negative --clip-min -1000 -o build/demo/shape.csv
./build/first/pulsefit-cpp build/demo/raw/overlap.csv \
  --template build/demo/shape.csv --negative \
  --peak-cutoff -100 --residual-cutoff 20 --max-pulses 4 --diagnostics
```

The demo returns two negative scales with a separation near 5.21 samples. The builder writes a positive unit-area template. Reuse it only for traces with compatible pulse shape and time units. Adjust the thresholds to the channel and electronics.

## Use the library

```sh
cmake --install build/first --config Release --prefix "$PWD/build/install"
cmake -S cpp/examples -B build/app -DCMAKE_PREFIX_PATH="$PWD/build/install"
cmake --build build/app --config Release
./build/app/my_fit data/templates/masterSpline.csv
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

The default tests use C++ and CTest. The [first-run test](tests/test_first_run.cmake) generates a new dataset, builds a template and checks one isolated pulse and an independent pair. The [seeded comparison](tests/test_regression.cpp) checks fitted values, the covariance matrix and residuals against [fixed historical results](../data/reference/README.md) for four waveforms. Those fits use known starting times. The [paired study](../study/README.md) runs the C++/Eigen automatic finder on the same inputs as Python. Its optional validation uses `retrySingle` on the accepted fit with the same trace, finder options and scalar noise. The function returns true only when it replaces the original single and fitter diagnostics with an accepted pair.

For additional command-line and template exchange checks, enable Python 3.10+ explicitly. These tests use only its standard library. Each fitter reads the other builder's template and processes the same held-out pair.

```sh
cmake -S cpp -B build/interop -DCMAKE_BUILD_TYPE=Release -DPULSEFIT_PYTHON_TESTS=ON
cmake --build build/interop --parallel 4
(cd build/interop && ctest --output-on-failure)
```

## Compare fit speed

For the Python versus C++ study use the [paired replay and timing commands](../study/README.md#repeat-the-c-comparison). This requires a Release build with Eigen. The executable accepts one record per line containing a positive noise standard deviation and 128 space-separated ADC values. It receives no timing seeds or injected multiplicity. To repeat the optional retry on a trace from C++ code, use the same configuration for both calls.

```cpp
auto fit = pulsefit::findPulses(fitter, trace, cuts, sigma);
bool replaced = pulsefit::retrySingle(fitter, trace, fit, cuts, sigma, 5.0);
```

### C++ with and without Eigen

With both Release builds above, run the following from the repository root.

```sh
cmake --build build/first --target fit_benchmark
cmake --build build/eigen --target fit_benchmark
python3 cpp/benchmarks/compare.py build/first/fit_benchmark build/eigen/fit_benchmark
```

The [C++ benchmark](benchmarks/fit.cpp) pre-generates 64 synthetic traces per case, each with 128 samples and a different arrival phase. It checks recovery before timing. It measures seeded fits for one, two and four pulses and an automatic search on the same two-pulse traces. File input, pulse generation and initialization are outside the timed loop.

The [comparison script](benchmarks/compare.py) alternates build order for eight rounds of 8,192 traces per case, checks result checksums and reports median nanoseconds per trace. The speedup is standard time divided by Eigen time. Values above 1 favor Eigen. Use `--rounds` and `--traces` to change the run length. To measure one executable without Python, run `./build/eigen/fit_benchmark data/templates/masterSpline.csv 8192`.
