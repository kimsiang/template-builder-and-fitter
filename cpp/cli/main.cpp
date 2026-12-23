#include <pulsefit/PulseFinder.hpp>
#include <pulsefit/TemplateIO.hpp>
#include "Waveform.hpp"

#include <iomanip>

namespace {
using namespace pulsefit::cli;
using pulsefit::TemplateFitter;

void help() {
    std::cout << R"(Usage: pulsefit-cpp --template FILE [OPTIONS] TRACE.csv
       pulsefit-cpp --template FILE --times 28,34 TRACE.csv

Read one waveform (use - for stdin). CSV rows are value, time,value or
time,value,sigma. The header is optional. Output is JSON on stdout.
By default, search a contiguous trace for pulses. Use explicit guesses
for gapped data, arbitrary coordinates or a known number of pulses.

  --template FILE       spline coefficients or evenly sampled template CSV
  --times T[,T...]      initial times, in the same coordinates as the input
  --noise S             common sigma (default 1, omit with a sigma column)
  --accuracy EPS        convergence tolerance in time units (default 1e-4)
  --iterations N        maximum Newton updates (default 200)
  --diagnostics         include covariance, fitted values and weighted residuals

Automatic search only:
  --negative            look for downward pulses (default upward)
  --peak-cutoff X       absolute raw ADC threshold (default -1625)
  --residual-cutoff X   residual threshold in ADC units (default 10)
  --scale-cutoff X      minimum absolute scale (default 30)
  --ratio-cutoff X      minimum scale ratio to primary (default 0.025)
  --wiggle-room X       time tolerance around the peak (default 2)
  --dead-time X         minimum separation in samples (default 3)
  --max-pulses N        pulse cap including the primary (default 8)
)";
}

struct Args {
    std::string shape, input;
    pulsefit::FinderOptions finder;
    Vector guesses;
    double noise = 1.0, accuracy = 1e-4;
    std::size_t iterations = 200;
    bool explicitNoise = false, diagnostics = false;
};

Args parse(int argc, char** argv) {
    Args a;
    bool finderFlags = false;
    for (int i = 1; i < argc; ++i) {
        const std::string flag = argv[i];
        auto value = [&]() -> std::string {
            if (++i >= argc) throw std::invalid_argument("missing argument for " + flag);
            return argv[i];
        };
        if (flag == "--template") a.shape = value();
        else if (flag == "--times") a.guesses = split(value(), flag);
        else if (flag == "--noise") {
            a.noise = number(value(), flag);
            a.explicitNoise = true;
        } else if (flag == "--iterations") a.iterations = count(value(), flag);
        else if (flag == "--accuracy") a.accuracy = number(value(), flag);
        else if (flag == "--diagnostics") a.diagnostics = true;
        else if (flag == "-" || (!flag.empty() && flag[0] != '-')) {
            if (!a.input.empty()) throw std::invalid_argument("expected just one trace path");
            a.input = flag;
        } else {
            finderFlags = true;
            if (flag == "--negative") a.finder.negativePolarity = true;
            else if (flag == "--peak-cutoff") a.finder.peakCutoff = number(value(), flag);
            else if (flag == "--residual-cutoff") a.finder.residualCutoff = number(value(), flag);
            else if (flag == "--scale-cutoff") a.finder.scaleCutoff = number(value(), flag);
            else if (flag == "--ratio-cutoff") a.finder.ratioCutoff = number(value(), flag);
            else if (flag == "--wiggle-room") a.finder.wiggleRoom = number(value(), flag);
            else if (flag == "--dead-time") a.finder.deadTime = number(value(), flag);
            else if (flag == "--max-pulses") a.finder.maxPulses = count(value(), flag);
            else throw std::invalid_argument("unknown option " + flag);
        }
    }
    if (a.input.empty() || a.shape.empty())
        throw std::invalid_argument("supply --template FILE and a waveform path (see --help)");
    if (finderFlags && !a.guesses.empty())
        throw std::invalid_argument("automatic search options cannot be combined with --times");
    return a;
}

void array(const Vector& values) {
    std::cout << '[';
    for (std::size_t i = 0; i < values.size(); ++i)
        std::cout << (i ? ", " : "") << values[i];
    std::cout << ']';
}

void report(const TemplateFitter& fitter, const TemplateFitter::Output& result,
            bool diagnostics) {
    std::cout << std::setprecision(17) << std::boolalpha
              << "{\n  \"status\": \"" << result.status << "\",\n  \"converged\": " << result.converged
              << ",\n  \"iterations\": " << result.iterations;
    if (!result.times.empty()) {
        std::cout << ",\n  \"times\": ";
        array(result.times);
        std::cout << ",\n  \"scales\": ";
        array(result.scales);
        std::cout << ",\n  \"pedestal\": " << result.pedestal
                  << ",\n  \"ndof\": " << result.ndof
                  << ",\n  \"reduced_chi2\": " << result.chi2;
        if (diagnostics) {
            std::cout << ",\n  \"model\": ";
            array(result.model);
            std::cout << ",\n  \"weighted_residuals\": ";
            array(result.residuals);
            if (result.converged) {
                const auto& cov = fitter.covariance();
                std::cout << ",\n  \"covariance\": [";
                for (std::size_t i = 0; i < cov.size(); ++i) {
                    std::cout << (i ? ",\n    " : "\n    ");
                    array(cov[i]);
                }
                std::cout << "\n  ]";
            }
        }
    }
    std::cout << "\n}\n";
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc == 1 || (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h"))) {
        help();
        return argc == 1 ? 2 : 0;
    }
    const auto args = parse(argc, argv);
    const auto shape = pulsefit::loadTemplate(args.shape);
    TemplateFitter fitter(shape.values, shape.tMin, shape.tMax);
    fitter.setMaxIterations(args.iterations);
    fitter.setAccuracy(args.accuracy);
    auto trace = readTrace(args.input, args.guesses.empty(), args.noise, args.explicitNoise);
    TemplateFitter::Output result;
    if (args.guesses.empty()) {
        result = pulsefit::findPulses(fitter, trace.value, args.finder, trace.sigma);
        for (auto& time : result.times) time += trace.time.front();
    } else {
        result = fitter.discontiguousFit(trace.value, trace.time, args.guesses, trace.sigma);
    }
    report(fitter, result, args.diagnostics);
    return result.converged ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << "pulsefit-cpp: " << e.what() << '\n';
    return 2;
}
