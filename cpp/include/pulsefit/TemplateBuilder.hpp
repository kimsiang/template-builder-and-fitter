#pragma once

#include <pulsefit/TemplateIO.hpp>

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace pulsefit {

struct BuilderOptions {
    bool negativePolarity = false;
    std::size_t baselineSamples = 16;  // Immediately before the integration window.
    std::size_t preSamples = 12;
    std::size_t postSamples = 68;
    std::size_t phaseBins = 10;
    double minSnr = 8.0;
    double minHeight = 0.0;
    std::string timing = "cdf";        // "cdf" for uniform phases or "parabolic".
    std::optional<double> clipMin;     // Inclusive lower and upper clipping limits.
    std::optional<double> clipMax;
};

struct TemplateBuild {
    TemplateData shape;                // Unit area, positive peak near zero, 0.01-sample step.
    std::size_t accepted = 0;
    std::map<std::string, std::size_t> rejected;
    std::vector<std::size_t> phaseCounts;
    double peakOffset = 0.0;
    double medianNoise = 0.0;
    double area() const;
};

// Train on contiguous, equally spaced traces of isolated pulses from one channel.
// Invalid inputs, insufficient phase coverage or an unusable shape throw
// std::invalid_argument. Individual quality cut failures appear in rejected.
TemplateBuild buildTemplate(const std::vector<std::vector<double>>& traces,
                            const BuilderOptions& options = {});

}  // namespace pulsefit
