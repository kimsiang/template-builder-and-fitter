// Replay the study's digitized waveforms without using truth to seed the fit.
#include <pulsefit/PulseFinder.hpp>
#include <pulsefit/TemplateIO.hpp>
#include <Eigen/Core>

#include <algorithm>
#include <chrono>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
struct Waveform {
    double sigma;
    std::vector<double> adc;
};

std::vector<Waveform> load(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open " + path);
    std::vector<Waveform> rows;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream fields(line);
        Waveform row{0, std::vector<double>(128)};
        auto invalid = [&]() {
            throw std::runtime_error(path + ":" + std::to_string(rows.size() + 1) +
                                     ": expected positive sigma followed by 128 finite samples");
        };
        if (!(fields >> row.sigma) || !(row.sigma > 0) || !std::isfinite(row.sigma)) invalid();
        for (auto& x : row.adc) {
            if (!std::isspace(fields.peek()) || !(fields >> x) || !std::isfinite(x)) invalid();
        }
        if (!(fields >> std::ws).eof()) invalid();
        rows.push_back(std::move(row));
    }
    if (input.bad() || rows.empty()) throw std::runtime_error("empty or unreadable input: " + path);
    return rows;
}

void emit(std::ostream& out, const pulsefit::TemplateFitter::Output& fit, bool changed) {
    std::vector<std::pair<double, double>> hits;
    if (fit.converged) {
        for (std::size_t i = 0; i < fit.times.size(); ++i)
            hits.emplace_back(fit.times[i], fit.scales.at(i));
        std::sort(hits.begin(), hits.end());
    }
    out << fit.status << ',' << hits.size();
    for (std::size_t i = 0; i < 4; ++i) {
        if (i < hits.size()) out << ',' << hits[i].first << ',' << hits[i].second;
        else out << ",,";
    }
    out << ',';
    if (fit.converged) out << fit.chi2;
    out << ',' << static_cast<int>(changed) << '\n';
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc == 2 && std::string(argv[1]) == "--version") {
        std::cout << "PulseFit " << PULSEFIT_VERSION << " | " << PULSEFIT_COMPILER
                  << " | Eigen " << EIGEN_WORLD_VERSION << '.' << EIGEN_MAJOR_VERSION
                  << '.' << EIGEN_MINOR_VERSION << " | " << PULSEFIT_CONFIGURATION << '\n';
        return 0;
    }
    const bool retry = argc == 5 && std::string(argv[4]) == "--retry";
    const bool timing = argc == 4 && std::string(argv[3]) == "--time";
    if ((argc != 4 && !retry) || (!timing && std::string(argv[3]).rfind("--", 0) == 0))
        throw std::invalid_argument("usage: pulsefit_replay TEMPLATE.csv INPUT.txt "
                                    "OUTPUT.csv [--retry] or TEMPLATE.csv INPUT.txt --time");

    const auto shape = pulsefit::loadTemplate(argv[1]);
    pulsefit::TemplateFitter fitter(shape.values, shape.tMin, shape.tMax);
    const auto rows = load(argv[2]);
    // Keep these cuts identical to selection in study/experiment.py.
    pulsefit::FinderOptions cfg;
    cfg.negativePolarity = true;
    cfg.peakCutoff = -100;
    cfg.residualCutoff = 20;
    cfg.ratioCutoff = 0.025;
    cfg.deadTime = 3;
    cfg.scaleCutoff = 30;
    cfg.maxPulses = 4;
    const auto find = [&](const Waveform& row) {
        return pulsefit::findPulses(fitter, row.adc, cfg, row.sigma);
    };

    if (timing) {
        for (std::size_t i = 0; i < std::min<std::size_t>(32, rows.size()); ++i) find(rows[i]);
        using Clock = std::chrono::steady_clock;
        std::size_t hitCount = 0;
        const auto start = Clock::now();
        for (const auto& row : rows) {
            const auto fit = find(row);
            if (fit.converged) hitCount += fit.times.size();
        }
        const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start);
        std::cout << elapsed.count() << ',' << hitCount << '\n';
        return 0;
    }

    namespace fs = std::filesystem;
    const fs::path output(argv[3]);
    if (fs::is_symlink(output) || fs::exists(output))
        throw std::invalid_argument("choose a new output file");
    std::ofstream out(output);
    if (!out) throw std::runtime_error("cannot open " + output.string());
    out << "status,n_found,t0,s0,t1,s1,t2,s2,t3,s3,chi2,changed\n"
        << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const auto& row : rows) {
        auto fit = find(row);
        const bool changed = retry && pulsefit::retrySingle(fitter, row.adc, fit, cfg, row.sigma);
        emit(out, fit, changed);
    }
    out.close();
    if (!out) throw std::runtime_error("write failed for " + output.string());
} catch (const std::exception& e) {
    std::cerr << "pulsefit_replay: " << e.what() << '\n';
    return 1;
}
