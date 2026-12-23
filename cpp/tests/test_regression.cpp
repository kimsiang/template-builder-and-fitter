#include <TemplateFitter.hh>
#include <pulsefit/TemplateIO.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
using Vector = std::vector<double>;

void require(bool ok, const std::string& what) {
    if (!ok) throw std::runtime_error(what);
}

void compare(TemplateFitter& fitter, const std::string& root, const std::string& label) {
    std::ifstream ref(root + "/tests/reference/" + label + ".txt");
    std::ifstream csv(root + "/examples/traces/" + label + ".csv");
    std::size_t k = 0, n = 0;
    ref >> k >> n;
    require(ref && csv && k > 0 && n > 2 * k + 1, "missing/invalid fixture " + label);
    Vector seeds(k), times(n), errors(n);
    std::vector<short> adc(n);
    for (auto& seed : seeds) ref >> seed;
    std::string header;
    std::getline(csv, header);
    for (std::size_t i = 0; i < n; ++i) {
        char a, b;
        csv >> times[i] >> a >> adc[i] >> b >> errors[i];
        require(csv && a == ',' && b == ',', label + " malformed row");
    }
    auto fit = label == "gapped" ? fitter.discontiguousFit(adc, times, seeds, errors)
                                 : fitter.fit(adc, seeds, errors);
    require(fit.converged && fit.times.size() == k && fit.scales.size() == k &&
            fit.ndof == n - 2 * k - 1 && fit.residuals.size() == n &&
            fit.model.size() == n && fit.residuals == fitter.getResiduals(), label + ": " + fit.status);
    double maxAbs = 0;
    auto check = [&](double actual, const std::string& parameter) {
        double expected;
        require(bool(ref >> expected), label + ": truncated reference");
        const double diff = std::abs(actual - expected);
        maxAbs = std::max(maxAbs, diff);
        if (!std::isfinite(actual) || !(diff <= 1e-10 * std::max({1., std::abs(expected), std::abs(actual)}))) {
            std::ostringstream error;
            error << std::setprecision(17) << label << ' ' << parameter
                  << " expected " << expected << " got " << actual;
            throw std::runtime_error(error.str());
        }
    };
    for (auto value : fit.times) check(value, "time");
    for (auto value : fit.scales) check(value, "scale");
    check(fit.pedestal, "pedestal");
    check(fit.chi2, "reduced chi2");
    for (std::size_t i = 0; i < 2 * k + 1; ++i)
        for (std::size_t j = 0; j < 2 * k + 1; ++j)
            check(fitter.getCovariance(static_cast<int>(i), static_cast<int>(j)), "covariance");
    for (auto value : fit.residuals) check(value, "residual");
    std::string extra;
    require(!(ref >> extra) && !(csv >> extra), "fixture has extra data");
    std::cout << label << "  max absolute difference = " << maxAbs << '\n';
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("pass project root");
    const std::string root(argv[1]);
    const auto t = pulsefit::loadTemplate(root + "/pulsefit/data/masterSpline.csv");
    TemplateFitter fitter(t.values, t.tMin, t.tMax);
    for (const auto* label : {"positive", "negative", "gapped", "overlap"})
        compare(fitter, root, label);
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
