# PulseFit · Template builder and fitter

Build a channel template from isolated ADC waveforms, then use it to measure the times and signed scales of overlapping pulses. Python and C++ work independently and exchange templates through CSV. Neither requires an event-processing framework or ROOT.

## Start here

| I want to… | Open | What I need |
|---|---|---|
| Understand template fitting | [From a SiPM to a fit](docs/method.md) | Worked example with phase averages and weighted least squares |
| Build and fit my first pulses in C++ | **[First steps with C++](docs/cpp/README.md)** | C++17 compiler and CMake 3.16+ |
| Fit a waveform in Python | **[Python quick start](pulsefit/README.md)** | Python 3.10+ |
| Understand the fits and the pileup study | **[Jupyter manual](PulseFit-Tutorial.ipynb)** · [PDF](docs/PulseFit-Tutorial.pdf) · [Offline HTML](docs/PulseFit-Tutorial.html) | Download the PDF or HTML to read offline |
| Link the fitter to a C++ analysis | [Library guide](cpp/README.md#use-the-library) · [Example project](cpp/examples/) | CMake and the installed PulseFit library |

![Two fitted downward pulses, the ADC samples and normalized residuals](docs/figures/cpp-pair.png)

*The [C++ tutorial](docs/cpp/README.md) builds a template from 200 simulated single pulses. Applied to an independent pair, the fit recovers a separation of 5.21 samples for an injected 5.20. Blue and brown show the individual pulses on a shared baseline.*

## Compare Python and C++ on the same trace

Clone the project or download and extract the ZIP. Run the examples from the folder containing `cpp/` and `data/`.

```sh
git clone https://github.com/kimsiang/template-builder-and-fitter.git
cd template-builder-and-fitter
```

Both examples below use the supplied [upward-pulse trace](data/traces/overlap.csv) and [reference template](data/templates/masterSpline.csv). Expect `converged` to be true and times near **28.2522** and **33.6430** samples. Add `--times 28,34` to supply initial guesses.

### Python

```sh
python3 -m pulsefit data/traces/overlap.csv
```

### C++

```sh
cmake -S cpp -B build/first -DCMAKE_BUILD_TYPE=Release
cmake --build build/first --config Release --parallel 4
./build/first/pulsefit-cpp --template data/templates/masterSpline.csv \
  data/traces/overlap.csv
```

With a multi-configuration generator, look in `build/first/Release/` for the executable. [Eigen acceleration](cpp/README.md#optional-eigen-support) is optional.

## Repository map

| Location | Contents |
|---|---|
| [cpp/](cpp/) | C++ library, commands, examples, tests and benchmarks |
| [pulsefit/](pulsefit/) | Python package and command implementations |
| [examples/](examples/) · [tests/](tests/) | Python examples and test suite |
| [data/](data/) | Shared calibration, original [ROOT file](data/templates/fitTemplate.root), synthetic inputs and fixed reference fits |
| [study/](study/) | Python Monte Carlo study, event tables and [efficiency results](study/efficiency.csv) |
| [docs/](docs/) · [tools/](tools/) | Manual, C++ walkthrough, figures and reproducible export scripts |

**Updating an existing checkout?** The [path migration table](data/README.md#update-older-scripts) maps the old calibration, trace and reference paths to `data/`. The Python import and `pip install .` still work from the repository root.

## Validation

Run `python3 -m unittest discover` for Python. For C++, run `ctest -C Release --output-on-failure` in `build/first/`. The [C++ validation guide](cpp/README.md#validation) also covers template exchange between languages.

### Python and C++ with Eigen

Both finders separated **3,460 of 3,500** equal-amplitude simulated pairs above 5 ns at 1.65 ADC noise. On the full grid, 19 of 50,700 pairs passed in only one implementation. The C++/Eigen build ran **149.7× faster** on the pair workload in the single-worker timing test. This ratio depends on hardware and workload.

See the [paired comparison](study/README.md#python-and-c-with-eigen) for the settings, timing data and independent retry check. The [manual](docs/README.md) distinguishes simulated efficiency from detector performance.

## Provenance

PulseFit adapts the 2016 algorithms by Aaron Fienberg and the sampling conventions of the module by Kim Siang Khaw. The [unaltered historical source](https://github.com/kimsiang/template-builder-and-fitter/tree/cd1b66844948f9758613be055f809f8f9785a18e/cpp/original) remains available in Git history. The supplied sources did not specify a redistribution license.
