// Generate calibration and held-out waveforms using only the C++17 standard library.
#include <cmath>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

namespace {
namespace fs = std::filesystem;
constexpr int trainingCount = 200;
constexpr double pedestal = 120.0, sigma = 1.65;
struct Pulse { double time, height; };

// A fast rise and a slower decay, with the maximum at lag zero.
double shape(double lag) {
    const double u = 1 + lag / 3.5;
    return u > 0 ? u * u * u * std::exp(3 * (1 - u)) : 0;
}

void writeTrace(const fs::path& path, std::mt19937& rng, std::initializer_list<Pulse> pulses) {
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(path);
    out << "time,value,sigma\n";
    for (int i = 0; i < 128; ++i) {
        // Twelve uniform draws give approximately normal noise with unit variance.
        double noise = -6;
        for (int j = 0; j < 12; ++j) noise += rng() * 0x1p-32;
        double adc = pedestal + sigma * noise;
        for (auto p : pulses) adc -= p.height * shape(i - p.time);
        out << i << ',' << std::lround(adc) << ',' << sigma << '\n';
    }
    out.close();
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("usage: pulsefit_demo_data OUTPUT_DIR");
    const fs::path output(argv[1]);
    if (!fs::create_directories(output))
        throw std::runtime_error("choose a new output directory to avoid overwriting files");
    const auto calibration = output / "calibration", raw = output / "raw";
    if (!fs::create_directory(calibration) || !fs::create_directory(raw))
        throw std::runtime_error("could not create fresh calibration and raw directories");

    std::mt19937 training(7106), testing(7107);
    for (int i = 0; i < trainingCount; ++i) {
        const double time = 35 + (i + 0.5) / trainingCount;
        const double height = 550 + 300 * (training() * 0x1p-32);
        writeTrace(calibration / ("pulse_" + std::to_string(i) + ".csv"), training, {{time, height}});
    }
    writeTrace(raw / "single.csv", testing, {{35.28, 680}});
    writeTrace(raw / "overlap.csv", testing, {{34.35, 700}, {39.55, 400}});
    std::cout << "Wrote " << trainingCount << " synthetic calibration pulses to " << calibration
              << "\nHeld-out single and pair in " << raw
              << "\nInjected pair at 34.35 and 39.55 samples (gap 5.20).\n";
} catch (const std::exception& error) {
    std::cerr << "pulsefit_demo_data: " << error.what() << '\n';
    return 2;
}
