// Run the archived numerical fitter against the same fixtures as tests/test_regression.py.
#include "TemplateFitter.hh"
#include <TFile.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
}

int main(int argc, char** argv) try {
    require(argc == 4, "usage: check_fit fitTemplate.root trace.csv reference.txt");
    TFile file(argv[1], "READ");
    require(!file.IsZombie(), "cannot read ROOT calibration");
    TSpline3* shape = nullptr;
    file.GetObject("masterSpline", shape);
    require(shape != nullptr, "expected a TSpline3 named masterSpline");

    std::ifstream trace(argv[2]), ref(argv[3]);
    int pulses, samples;
    require(ref >> pulses >> samples && pulses >= 1 && samples > 3 &&
            pulses <= (samples - 2) / 2, "invalid reference dimensions");
    std::vector<double> seeds(pulses), time(samples), adc(samples), sigma(samples);
    for (double& seed : seeds)
        require(ref >> seed && std::isfinite(seed), "invalid time seed");

    std::string header;
    std::getline(trace, header);
    if (!header.empty() && header.back() == '\r') header.pop_back();
    require(header == "time,value,sigma", "expected time,value,sigma");
    bool contiguous = true;
    for (int i = 0; i < samples; ++i) {
        char a, b;
        require(trace >> time[i] >> a >> adc[i] >> b >> sigma[i] && a == ',' && b == ',' &&
                std::isfinite(time[i]) && std::isfinite(adc[i]) && std::isfinite(sigma[i]) &&
                sigma[i] > 0 && (!i || time[i] > time[i-1]), "invalid trace row");
        contiguous = contiguous && time[i] == i;
    }
    std::string extra;
    require(!(trace >> extra), "unexpected extra data in trace");

    // Match the 50,000-point sampling in TemplateFit_module.cc.
    TemplateFitter fitter;
    fitter.setTemplate(shape, shape->GetXmin(), shape->GetXmax(), 50000);
    fitter.setMaxIterations(200);
    const auto result = contiguous ? fitter.fit(adc, seeds, sigma)
                                   : fitter.discontiguousFit(adc, time, seeds, sigma);
    require(result.converged, "original fit did not converge");

    double largest = 0;
    auto check = [&](double value, const char* quantity) {
        double expected;
        require(ref >> expected && std::isfinite(expected), "invalid reference value");
        const double diff = std::abs(expected - value);
        const double limit = 1e-10 * std::max({1., std::abs(expected), std::abs(value)});
        if (!std::isfinite(value) || diff > limit) {
            std::cerr << std::setprecision(17) << quantity << " expected " << expected
                      << ", got " << value << '\n';
            throw std::runtime_error("reference mismatch");
        }
        largest = std::max(largest, diff);
    };
    for (double t : result.times) check(t, "time");
    for (double s : result.scales) check(s, "scale");
    check(result.pedestal, "pedestal");
    check(result.chi2, "reduced chi-square");
    for (int i = 0; i < 2*pulses + 1; ++i)
        for (int j = 0; j < 2*pulses + 1; ++j)
            check(fitter.getCovariance(i, j), "covariance");
    for (double r : fitter.getResiduals()) check(r, "weighted residual");
    require(!(ref >> extra), "unexpected extra data in reference");
    std::cout << argv[2] << "  max absolute difference = " << largest << '\n';
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
