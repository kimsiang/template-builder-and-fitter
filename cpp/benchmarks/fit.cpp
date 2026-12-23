// Time fits of a fixed, validated set of noisy traces. No file I/O in the timed loop.
#include <pulsefit/PulseFinder.hpp>
#include <pulsefit/TemplateIO.hpp>

#include <charconv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Vector = std::vector<double>;
constexpr double sigma = 1.65;
constexpr std::size_t phases = 64;
constexpr double times[] = {28.25, 33.65, 56.3, 75.9};
constexpr double scales[] = {1600, 630, 1100, 900};

double phase(std::size_t i) {
    return (i + 0.5) / phases - 0.5;
}

void benchmark(pulsefit::TemplateFitter& fitter, const char* name, const Vector& seeds,
               bool automatic, std::size_t count) {
    // Reinitialize for each case so both pair searches get identical waveforms.
    std::mt19937 rng(7103);
    std::vector<Vector> traces(phases, Vector(128));
    for (std::size_t i = 0; i < phases; ++i) {
        for (std::size_t j = 0; j < traces[i].size(); ++j) {
            // Sum twelve uniforms for reproducible, approximately normal unit noise.
            double noise = -6;
            for (int k = 0; k < 12; ++k) noise += rng() * 0x1p-32;
            double value = 125 + sigma * noise;
            for (std::size_t k = 0; k < seeds.size(); ++k)
                value += scales[k] * fitter.evaluate(j - times[k] - phase(i));
            traces[i][j] = std::round(value);
        }
    }
    auto fit = [&](const Vector& trace) {
        return automatic ? pulsefit::findPulses(fitter, trace, {}, sigma)
                         : fitter.fit(trace, seeds, sigma);
    };

    // Warm up and guard against speedups from failed fits or missed hits.
    for (std::size_t i = 0; i < phases; ++i) {
        const auto result = fit(traces[i]);
        if (!result.converged || result.times.size() != seeds.size())
            throw std::runtime_error(std::string(name) + " failed at phase " + std::to_string(i));
        for (std::size_t k = 0; k < seeds.size(); ++k) {
            if (std::abs(result.times[k] - times[k] - phase(i)) > 0.1 ||
                std::abs(result.scales[k] / scales[k] - 1) > 0.1)
                throw std::runtime_error(std::string(name) + " failed recovery check");
        }
    }

    using Clock = std::chrono::steady_clock;
    double checksum = 0;
    const auto start = Clock::now();
    for (std::size_t i = 0; i < count; ++i) {
        const auto result = fit(traces[i % phases]);
        if (!result.converged || result.times.size() != seeds.size())
            throw std::runtime_error(std::string(name) + " failed in timed loop");
        checksum += result.pedestal + result.chi2;
        for (std::size_t k = 0; k < seeds.size(); ++k)
            checksum += result.times[k] + result.scales[k];
    }
    const std::chrono::duration<double, std::nano> elapsed = Clock::now() - start;
    if (!std::isfinite(checksum)) throw std::runtime_error("nonfinite fit results");
    std::cout << name << ',' << count << ',' << std::fixed << std::setprecision(2)
              << elapsed.count() / count << ',' << std::setprecision(8) << checksum << '\n';
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 3) throw std::invalid_argument("usage: fit_benchmark masterSpline.csv TRACE_COUNT");
    std::size_t count{};
    const std::string arg = argv[2];
    const auto end = arg.data() + arg.size();
    const auto parsed = std::from_chars(arg.data(), end, count);
    if (parsed.ec != std::errc{} || parsed.ptr != end || !count)
        throw std::invalid_argument("TRACE_COUNT must be a positive integer");
    const auto shape = pulsefit::loadTemplate(argv[1]);
    pulsefit::TemplateFitter fitter(shape.values, shape.tMin, shape.tMax);
    std::cout << "case,traces,ns_per_trace,checksum\n";
    benchmark(fitter, "seeded_single", {28}, false, count);
    benchmark(fitter, "seeded_pair", {28, 34}, false, count);
    benchmark(fitter, "automatic_pair", {28, 34}, true, count);
    benchmark(fitter, "seeded_four", {28, 34, 56, 76}, false, count);
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
