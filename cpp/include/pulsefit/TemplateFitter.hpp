#pragma once

// Standalone adaptation of Aaron Fienberg's TemplateFitter (2016).
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace pulsefit {

class TemplateFitter {
public:
    struct Output {
        std::vector<double> times;
        std::vector<double> scales;  // signed coefficients in the supplied template normalization
        double pedestal = 0.0;
        double chi2 = 0.0;           // reduced chi square, as in the original API
        bool converged = false;
        std::string status = "no_fit";
        std::size_t iterations = 0;  // number of linear solves, including the final evaluation
        std::size_t ndof = 0;
        std::vector<double> residuals;  // (data - model) / sigma
        std::vector<double> model;      // predicted values in input units
    };

    // The old dimension arguments remain valid as hints. Sizes follow each input.
    explicit TemplateFitter(int nPulses = 0, int nSamples = 0);
    TemplateFitter(const std::vector<double>& values, double tMin, double tMax);

    // Works with a ROOT TSpline3 or another object providing Eval(double).
    // No reference to the spline is retained after sampling.
    template<class Spline>
    TemplateFitter(const Spline* spline, double tMin, double tMax,
                   int nPulses = 0, int nSamples = 0) : TemplateFitter(nPulses, nSamples) {
        setTemplate(spline, tMin, tMax);
    }

    template<class Spline>
    void setTemplate(const Spline* spline, double tMin, double tMax, int points = 1000) {
        if (!spline || points < 2 || !std::isfinite(tMin) || !std::isfinite(tMax)
            || !(tMax > tMin) || !std::isfinite(tMax - tMin))
            throw std::invalid_argument("invalid spline, range or grid size");
        const double dx = (tMax - tMin) / (points - 1);
        std::vector<double> values(static_cast<std::size_t>(points));
        double previous = tMin;
        for (int i = 0; i < points; ++i) {
            const double t = i == points - 1 ? tMax : tMin + i * dx;
            if (i && t <= previous)
                throw std::invalid_argument("spline grid spacing too small for time origin");
            values[i] = spline->Eval(t);
            previous = t;
        }
        setTemplate(values, tMin, tMax);
    }

    void setTemplate(const std::vector<double>& values, double tMin, double tMax);
    std::size_t getNTemplatePoints() const;
    double evaluate(double relativeTime) const;

    double getAccuracy() const { return accuracy_; }
    void setAccuracy(double value);
    std::size_t getMaxIterations() const { return maxIterations_; }
    // Zero performs a fixed-time linear solve and returns iteration_limit.
    void setMaxIterations(std::size_t value) { maxIterations_ = value; }

    // Contiguous times 0, 1, ..., N-1. Noise is a scalar sigma or a vector of N sigmas.
    template<class Sample, class Noise = double>
    Output fit(const std::vector<Sample>& trace, double guess, const Noise& noise = 1.0) {
        return fit(trace, std::vector<double>{guess}, noise);
    }

    template<class Sample, class Noise = double>
    Output fit(const std::vector<Sample>& trace, const std::vector<double>& guesses,
               const Noise& noise = 1.0) {
        return solve(asDoubles(trace), {}, guesses, sigmas(noise, trace.size()));
    }

    // Explicit coordinates, e.g. after excluding clipped or missing samples.
    template<class Sample, class Time, class Noise = double>
    Output discontiguousFit(const std::vector<Sample>& trace, const std::vector<Time>& times,
                            double guess, const Noise& noise = 1.0) {
        return discontiguousFit(trace, times, std::vector<double>{guess}, noise);
    }

    template<class Sample, class Time, class Noise = double>
    Output discontiguousFit(const std::vector<Sample>& trace, const std::vector<Time>& times,
                            const std::vector<double>& guesses, const Noise& noise = 1.0) {
        if (times.size() != trace.size()) {
            clearDiagnostics();
            throw std::invalid_argument("sample time count must match trace length");
        }
        return solve(asDoubles(trace), asDoubles(times), guesses, sigmas(noise, trace.size()));
    }

    // Diagnostics of the last fit on this instance. Parameter order is times, scales, pedestal.
    void clearDiagnostics();
    std::vector<double> getResiduals() const { return residuals_; }
    double getCovariance(int i, int j) const;
    const std::vector<std::vector<double>>& covariance() const;

private:
    template<class T>
    static std::vector<double> asDoubles(const std::vector<T>& v) {
        static_assert(std::is_arithmetic_v<T>, "numeric vector required");
        return {v.begin(), v.end()};
    }
    static const std::vector<double>& asDoubles(const std::vector<double>& v) { return v; }

    template<class Noise>
    static decltype(auto) sigmas(const Noise& noise, std::size_t n) {
        if constexpr (std::is_arithmetic_v<Noise>)
            return std::vector<double>(n, static_cast<double>(noise));
        else
            return asDoubles(noise);
    }

    Output solve(const std::vector<double>& trace, const std::vector<double>& times,
                 const std::vector<double>& guesses, const std::vector<double>& errors);
    struct Shape;
    std::shared_ptr<const Shape> shape_;
    double accuracy_ = 1e-4;
    std::size_t maxIterations_ = 200;
    std::vector<double> residuals_;
    std::vector<std::vector<double>> covariance_;
};

}  // namespace pulsefit
