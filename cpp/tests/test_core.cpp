#include <pulsefit/TemplateFitter.hpp>

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using pulsefit::TemplateFitter;
using Vector = std::vector<double>;

void check(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

void near(double actual, double expected, const std::string& field, double tolerance = 1e-11) {
    check(std::abs(actual - expected) <= tolerance,
          field + ": expected " + std::to_string(expected) + ", got " + std::to_string(actual));
}

template<class Error = std::invalid_argument, class F>
void rejects(F action, const char* what) {
    try { action(); }
    catch (const Error&) { return; }
    throw std::runtime_error(std::string("expected exception for ") + what);
}

struct Parabola {
    double Eval(double t) const { return 4 - t * t; }
};

void testAnalyticFit() {
    TemplateFitter fitter(1, 5);
    {
        const Parabola pulse;
        fitter.setTemplate(&pulse, -4, 4, 9);
    }  // The fitter owns the sampled shape.
    check(fitter.getNTemplatePoints() == 9, "wrong sampling resolution");
    near(fitter.evaluate(0.5), 3.5, "linear interpolation");
    near(fitter.evaluate(-4), 0, "open lower endpoint");
    near(fitter.evaluate(4), 0, "open upper endpoint");
    near(fitter.evaluate(std::nextafter(4., 0.)), -12, "last interpolation interval");

    // 5 + 2*(4-x^2) + r, x = -2..2. The perturbation r is orthogonal
    // to 1, x and x^2, so the exact solution and Hessian are known.
    const std::vector<short> adc{6, 9, 13, 13, 4};
    const auto fit = fitter.fit(adc, 2.0, 2);
    check(fit.converged && fit.status == "ok" && fit.ndof == 2, "analytic fit: " + fit.status);
    near(fit.times.at(0), 2, "time");
    near(fit.scales.at(0), 2, "scale");
    near(fit.pedestal, 5, "pedestal");
    near(fit.chi2, 1.25, "reduced chi square");
    const Vector pulls{0.5, -1, 0, 1, -0.5};
    check(fit.residuals.size() == pulls.size() && fit.residuals == fitter.getResiduals(),
          "residual count or cache");
    for (std::size_t i = 0; i < pulls.size(); ++i) near(fit.residuals[i], pulls[i], "pull");

    // Inverse Hessian for known sigma=2. No additional reduced-chi-square factor.
    const double expected[3][3] = {{1./40, 0, 0}, {0, 2./7, -4./7}, {0, -4./7, 68./35}};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            near(fitter.getCovariance(i, j), expected[i][j], "covariance");
    rejects<std::out_of_range>([&]{ fitter.getCovariance(0, 3); }, "bad covariance index");

    // A shifted, gapped trace has the opposite polarity and a different noise profile.
    const std::vector<float> times{8, 9, 11, 12};
    const auto clipped = fitter.discontiguousFit(std::vector<int>{5, -1, -1, 5}, times,
                                                 10., std::vector<float>{1, 2, 3, 4});
    check(clipped.converged && clipped.ndof == 1, "gapped fit: " + clipped.status);
    near(clipped.scales.at(0), -2, "negative scale");
    near(clipped.pedestal, 5, "gapped pedestal");
    near(clipped.chi2, 0, "gapped chi square");
    const auto repeated = fitter.fit(adc, 2.0);
    check(repeated.converged && repeated.ndof == 2, "repeated fit");
    near(repeated.chi2, 4 * fit.chi2, "chi square after changing sigma");
    near(fitter.getCovariance(0, 0), expected[0][0] / 4, "covariance after changing sigma");
    near(fit.residuals.at(0), 0.5, "prior output changed on reuse");

    fitter.setMaxIterations(0);
    const auto fixed = fitter.fit(adc, 2.0);
    check(!fixed.converged && fixed.status == "iteration_limit" && fixed.iterations == 1,
          "fixed-time linear solve");
    near(fixed.scales.at(0), 2, "fixed-time scale");
    check(fixed.residuals == fitter.getResiduals(), "fixed-time residuals");
    rejects<std::logic_error>([&]{ fitter.covariance(); }, "stale fixed-time covariance");
    fitter.setTemplate(Vector{0, 1, 0}, -1, 1);
    check(fitter.getResiduals().empty(), "stale residuals after replacing template");
}

void testScaleAndPrediction() {
    // Changing template units should only change the coefficient and its error.
    for (double factor : {1e-16, 1e16}) {
        Vector values;
        for (int i = -4; i <= 4; ++i) values.push_back((4 - i*i) * factor);
        TemplateFitter fitter(values, -4, 4);
        auto fit = fitter.fit(Vector{6, 9, 13, 13, 4}, 2, 2);
        check(fit.converged, "rescaled template: " + fit.status);
        near(fit.times.at(0), 2, "rescaled time");
        near(fit.scales.at(0) * factor, 2, "rescaled scale");
        near(fitter.getCovariance(1, 1) * factor * factor, 2./7, "rescaled variance");
        near(fit.pedestal, 5, "rescaled pedestal");
        near(fit.chi2, 1.25, "rescaled chi square");
    }
    const Parabola pulse;
    TemplateFitter fitter;
    fitter.setTemplate(&pulse, -4, 4, 9);
    const auto fit = fitter.fit(Vector{1e18, 11, 13, 11, 5}, 2, Vector{1e18, 1, 1, 1, 1});
    check(fit.converged, "low weight outlier: " + fit.status);
    near(fit.pedestal, 5, "outlier pedestal");
    near(fit.model.at(0), 5, "outlier prediction");
    near(fit.residuals.at(0), 1, "outlier pull");
}

void testInvalidInputs() {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const double huge = std::numeric_limits<double>::max();
    TemplateFitter f;
    const Vector y{0, 1, 3, 1, 0};
    rejects<std::logic_error>([&]{ f.fit(y, 2); }, "missing template");
    rejects<std::logic_error>([&]{ f.covariance(); }, "covariance before fit");
    rejects([&]{ f.setTemplate(Vector{1}, -1, 1); }, "one-point template");
    rejects([&]{ f.setTemplate(y, 1, 1); }, "zero template range");
    rejects([&]{ f.setTemplate(Vector{1, nan}, 0, 1); }, "NaN template");
    rejects([&]{ f.setTemplate(Vector{-huge, huge}, 0, 1); }, "derivative overflow");
    rejects([&]{ f.setTemplate(static_cast<const Parabola*>(nullptr), -1, 1); }, "null spline");
    const Parabola pulse;
    rejects([&]{ f.setTemplate(&pulse, 1e16, 1e16 + 4, 20); }, "unrepresentable grid");
    rejects([&]{ f.setAccuracy(0); }, "zero accuracy");
    rejects([&]{ f.setAccuracy(nan); }, "NaN accuracy");
    f.setTemplate(y, -2, 2);
    check(f.fit(y, 2).converged, "valid fit before malformed inputs");
    rejects([&]{ f.discontiguousFit(y, Vector{1, 2}, 2); }, "mismatched sample times");
    check(f.getResiduals().empty(), "stale residuals after invalid fit");
    rejects<std::logic_error>([&]{ f.covariance(); }, "stale covariance after invalid fit");
    rejects([&]{ f.fit(y, Vector{}); }, "no seeds");
    rejects([&]{ f.fit(y, Vector{1, 3}); }, "zero degrees of freedom");
    rejects([&]{ f.fit(y, nan); }, "NaN seed");
    rejects([&]{ f.fit(Vector{0, 1, inf, 0}, 2); }, "infinite sample");
    rejects([&]{ f.discontiguousFit(y, Vector{0, 1, 2, 3, nan}, 2); }, "NaN time");
    rejects([&]{ f.discontiguousFit(y, Vector{0, 1, 2, 2, 4}, 2); }, "duplicate times");
    rejects([&]{ f.discontiguousFit(y, Vector{0, 1, 3, 2, 4}, 2); }, "unsorted times");
    rejects([&]{ f.fit(y, 2, 0); }, "zero sigma");
    rejects([&]{ f.fit(y, 2, Vector{1, 1}); }, "mismatched sigma count");
    rejects([&]{ f.fit(y, 2, Vector{1, 1, 1, -1, 1}); }, "negative sigma");
    rejects([&]{ f.fit(y, 2, inf); }, "infinite sigma");
    rejects([&]{ f.fit(Vector{1, huge, 1, 0}, 2, 0.1); }, "weighted sample overflow");
}

void testUnidentifiableFits() {
    const Vector trace{1, 2, 3, 4, 5, 6, 7};
    TemplateFitter f(Vector{0, 1, 0}, -2, 2);
    auto failed = [&](const TemplateFitter::Output& fit, const std::string& reason) {
        check(!fit.converged && fit.status == reason && fit.times.empty() && fit.scales.empty(),
              "expected " + reason + ", got " + fit.status);
        check(f.getResiduals().empty(), "residuals after " + reason);
        rejects<std::logic_error>([&]{ f.covariance(); }, "covariance after failed fit");
    };
    failed(f.fit(Vector(7, 10), 3), "flat_trace");
    failed(f.fit(trace, Vector{3, 3}), "singular_linear_system");
    failed(f.fit(trace, 50), "singular_linear_system");
    f.setTemplate(Vector{1, 1, 1}, -1, 1);  // No timing sensitivity.
    failed(f.fit(trace, 3), "singular_time_system");
    f.setTemplate(Vector{0, 8}, -4, 4);  // A time shift is degenerate with the pedestal.
    failed(f.fit(trace, 3), "non_minimum");

    // The midpoint of two separated Gaussians is stationary by symmetry.
    // A single-pulse fit there has negative timing curvature, so a tiny
    // Newton step alone must not qualify it as a minimum.
    struct Gaussian {
        double Eval(double t) const { return std::exp(-t * t / 2); }
    } gaussian;
    f.setTemplate(&gaussian, -8, 8, 8193);
    Vector pair;
    for (int i = 0; i <= 40; ++i)
        pair.push_back(10 + 100 * (gaussian.Eval(i - 18) + gaussian.Eval(i - 22)));
    failed(f.fit(pair, 20), "non_minimum");
}
}  // namespace

int main() try {
    testAnalyticFit();
    testScaleAndPrediction();
    testInvalidInputs();
    testUnidentifiableFits();
} catch (const std::exception& ex) {
    std::cerr << "test_core: " << ex.what() << '\n';
    return 1;
}
