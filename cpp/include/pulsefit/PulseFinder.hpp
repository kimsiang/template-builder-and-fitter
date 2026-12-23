#pragma once

#include <pulsefit/TemplateFitter.hpp>

#include <cstddef>
#include <vector>

namespace pulsefit {

// Tune absolute ADC thresholds to the detector pedestal and the scale cut
// to the normalization of your template.
struct FinderOptions {
    bool negativePolarity = false;
    double peakCutoff = -1625;   // Raw ADC. Positive pulses > cut, negative < cut.
    double wiggleRoom = 2;       // Maximum displacement in sample periods.
    double residualCutoff = 10;  // ADC, independent of the noise used for fitting.
    double ratioCutoff = 0.025;  // Additional pulse scale relative to the primary.
    double scaleCutoff = 30;     // Absolute template multiplier.
    double deadTime = 3;         // Minimum separation in sample periods.
    std::size_t maxPulses = 8;   // Includes the initial pulse.
};

// Fit a contiguous trace indexed from zero. Times and signed scales are in
// discovery order (primary first). Only a converged result has valid fitter
// diagnostics. Rejection returns empty times and a status. Malformed inputs
// throw std::invalid_argument. Use a separate fitter per concurrent call.
TemplateFitter::Output findPulses(TemplateFitter& fitter, const std::vector<double>& trace,
                                  const FinderOptions& options = {}, double noise = 1.0);

TemplateFitter::Output findPulses(TemplateFitter& fitter, const std::vector<double>& trace,
                                  const FinderOptions& options, const std::vector<double>& errors);

// Optional second start for a poorly described single hit on a contiguous
// trace. Supply the original trace, fitter, cuts and scalar sample noise.
// Only an accepted retry replaces both the result and fitter diagnostics.
bool retrySingle(TemplateFitter& fitter, const std::vector<double>& trace,
                 TemplateFitter::Output& fit, const FinderOptions& cfg,
                 double noise, double chi2Limit = 5.0);

}  // namespace pulsefit
