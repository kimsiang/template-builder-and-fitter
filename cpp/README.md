# Original C++ builder and fitter

[original/](original/) preserves all 12 files from the supplied 2016 archive, including its five CMake files. The [CMake project here](CMakeLists.txt) compiles the numerical fitter and the ROOT builder directly from those sources. The [tests](tests/) and build instructions live outside the snapshot.

| Original component | Purpose |
|---|---|
| [TemplateFitter](original/template_fitter/src/) | Fits one or more seeded pulses using Eigen and a sampled template. |
| [template_builder.cxx](original/template_builder/template_builder.cxx) | Builds a template from positive pulses in a detector-specific ROOT tree. |
| [TemplateFitApplier](original/templateFitApplier/) | Selects hits and searches residuals for additional pulses using experiment data products. |
| [TemplateFit_module.cc](original/TemplateFit_module.cc) | Reads framework events, selects the channel calibration and invokes the fitter. |
| [GaussianFit_module.cc](original/GaussianFit_module.cc) | Provides the separate Gaussian fitting module. |

## Run the original fitter

From the **repository root**, use CMake 3.16+, a compiler supporting C++17 and the standard required by your ROOT build, ROOT 6 with its CMake package, and Eigen3 headers. The following commands build the original solver and run four tests without Python or the experiment framework.

```sh
cmake -S cpp -B build/cpp -DCMAKE_BUILD_TYPE=Release
cmake --build build/cpp --parallel
(cd build/cpp && ctest --output-on-failure)
```

If needed, pass `-DROOT_DIR=/path/to/directory/containing/ROOTConfig.cmake` and `-DEIGEN3_INCLUDE_DIR=/path/to/eigen3` when configuring. The Eigen directory must contain `Eigen/Dense`. With multi-configuration generators, build with `--config Release` and run `ctest -C Release`.

The [test driver](tests/check_fit.cpp) reads `masterSpline` from [fitTemplate.root](../examples/fitTemplate.root) and samples 50,000 points just as the original module does. It reads the same [traces](../examples/traces/) and [seeds and reference values](../tests/reference/README.md) as the Python tests. The cases cover positive and negative pulses, an overlapping pair and a trace with missing samples and varying noise.

For each case, the checks cover convergence, pulse times and scales, the pedestal, reduced χ², the full covariance matrix and every weighted residual. The fits use supplied starting times. Automatic hit selection and pileup efficiency are separate questions covered by the [Python notebook](../PulseFit-Tutorial.ipynb).

## Exercise the original builder

```sh
cmake --build build/cpp --target original_builder
python3 cpp/tests/check_builder.py build/cpp/original_builder
```

The second command is an optional test requiring PyROOT and NumPy. It creates 6,000 synthetic traces in a temporary directory and checks that the builder writes a finite 100-knot `masterSpline` with an aligned peak.

The original program expects a `std::vector<short>` branch called `xtal31Trace` in the tree `testPulseAnalyzer/pulseAnalyzer/calo0`. It assumes positive pulses with room for baseline and tail samples. It reads neighboring samples before checking waveform boundaries. Validate the input layout and reject edge peaks before running it. Use a fresh working directory because the program recreates `templateFile.root`.

The supplied [fitTemplate.root](../examples/fitTemplate.root) contains calibration objects, including a 1,000-knot `masterSpline`. It has no input waveform tree. The builder test exercises the archived settings and does not reproduce that calibration.

## Framework integration and file integrity

The [original CMake entry point](original/CMakeLists.txt) uses `art_make` and leaves the builder disabled. The full modules require the experiment's art, artg4, FHiCL and gm2 software and data products. The simulation path in `TemplateFit_module.cc` expects `runTimeFiles/fitTemplate.root` under the framework's gm2calo base directory. Data processing selects separate laser or beam templates per crystal.

The repository keeps one copy of the ROOT calibration at `examples/fitTemplate.root`. To check the original source and calibration bytes from the repository root, run `sha256sum -c cpp/SHA256SUMS` or `python3 -m unittest tests.test_original`.
