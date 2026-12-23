// Standalone adaptation of Aaron Fienberg's TemplateFitApplier (2016).
#include <pulsefit/PulseFinder.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace pulsefit {
namespace {
using Output = TemplateFitter::Output;

Output reject(const char* reason) {
    Output out{};
    out.converged = false;
    out.status = reason;
    return out;
}

void validate(const FinderOptions& cfg) {
    if (!std::isfinite(cfg.peakCutoff) || !std::isfinite(cfg.wiggleRoom) ||
        !std::isfinite(cfg.residualCutoff) || !std::isfinite(cfg.ratioCutoff) ||
        !std::isfinite(cfg.scaleCutoff) || !std::isfinite(cfg.deadTime) ||
        cfg.wiggleRoom <= 0 || cfg.residualCutoff < 0 || cfg.ratioCutoff < 0 ||
        cfg.ratioCutoff > 1 || cfg.scaleCutoff < 0 || cfg.deadTime < 0 || cfg.maxPulses == 0)
        throw std::invalid_argument("invalid pulse finder cuts or pulse limit");
}

bool acceptPileup(const Output& fit, const std::vector<double>& seeds, double length,
                  const FinderOptions& cfg, double sign) {
    if (!fit.converged) return false;
    for (std::size_t i = 0; i < seeds.size(); ++i) {
        if (fit.times[i] < 0 || fit.times[i] >= length ||
            std::abs(fit.times[i] - seeds[i]) >= 2 * cfg.wiggleRoom ||
            sign * fit.scales[i] <= cfg.scaleCutoff ||
            (i != 0 && fit.scales[i] / fit.scales.front() <= cfg.ratioCutoff))
            return false;
        for (std::size_t j = 0; j < i; ++j)
            if (std::abs(fit.times[i] - fit.times[j]) < cfg.deadTime) return false;
    }
    return true;
}
}  // namespace

TemplateFitter::Output findPulses(TemplateFitter& fitter, const std::vector<double>& trace,
                                  const FinderOptions& cfg, double noise) {
    if (!(noise > 0) || !std::isfinite(noise)) {
        fitter.clearDiagnostics();
        throw std::invalid_argument("noise must be finite and positive");
    }
    return findPulses(fitter, trace, cfg, std::vector<double>(trace.size(), noise));
}

TemplateFitter::Output findPulses(TemplateFitter& fitter, const std::vector<double>& trace,
                                  const FinderOptions& cfg, const std::vector<double>& errors) {
    fitter.clearDiagnostics();
    validate(cfg);
    if (errors.size() != trace.size())
        throw std::invalid_argument("expected one uncertainty per sample");
    for (std::size_t i = 0; i < trace.size(); ++i) {
        if (!std::isfinite(trace[i]) || !std::isfinite(errors[i]) || errors[i] <= 0)
            throw std::invalid_argument("expected finite samples and finite positive uncertainties");
    }
    if (trace.size() < 4) return reject("too_few_samples");
    const auto low = std::min_element(trace.begin(), trace.end());
    const auto high = std::max_element(trace.begin(), trace.end());
    if (*low == *high) return reject("flat_trace");
    const auto extreme = cfg.negativePolarity ? low : high;
    const double sign = cfg.negativePolarity ? -1.0 : 1.0;
    const double peak = static_cast<double>(extreme - trace.begin());
    const double length = static_cast<double>(trace.size());
    if (sign * (*extreme) <= sign * cfg.peakCutoff) return reject("below_peak_cutoff");
    if (peak <= cfg.wiggleRoom || peak + cfg.wiggleRoom >= length)
        return reject("peak_near_edge");

    // For N samples and p pulses, N - 2p - 1 must be strictly positive.
    const auto limit = std::min(cfg.maxPulses, (trace.size() - 2) / 2);
    Output best = reject("no_accepted_fit");
    auto single = fitter;
    for (const double offset : {0., 1., -1.}) {
        const double seed = peak + offset;
        if (seed < 0 || seed >= length) continue;
        auto fit = single.fit(trace, seed, errors);
        if (fit.converged && std::abs(fit.times.front() - peak) < cfg.wiggleRoom &&
            sign * fit.scales.front() > cfg.scaleCutoff) {
            best = std::move(fit);
            fitter = std::move(single);
            break;
        }
    }
    if (limit == 1) return best;

    // A nearby pulse can pull the single fit off the peak. Probe at a fixed
    // time, also when all three attempts failed. Keep the probe's diagnostics
    // and zero iteration limit separate from the caller's accepted fit.
    Output probe;
    const Output* basis = &best;
    if (!best.converged || std::abs(best.times.front() - peak) > 1) {
        auto fixed = fitter;
        fixed.setMaxIterations(0);
        probe = fixed.fit(trace, peak, errors);
        if (probe.times.empty() || probe.residuals.size() != trace.size()) return best;
        basis = &probe;
    }

    while (basis->times.size() < limit) {
        // Use a symmetric mask around the raw peak. This also handles
        // fractional dead times and an empty search window at either edge.
        std::size_t index = trace.size();
        double strongest = cfg.residualCutoff;
        for (std::size_t i = 0; i < trace.size(); ++i) {
            // At zero dead time the raw peak is still an occupied seed.
            const double distance = std::abs(static_cast<double>(i) - peak);
            if (distance == 0 || distance < cfg.deadTime) continue;
            const double adc = sign * basis->residuals[i] * errors[i];
            if (adc > strongest) {
                strongest = adc;
                index = i;
            }
        }
        if (index == trace.size()) break;

        // Work on a copy sharing the immutable template so a rejected
        // candidate cannot overwrite the accepted residuals or covariance.
        auto trial = fitter;
        auto seeds = basis->times;
        seeds.push_back(0);
        bool added = false;
        for (const double offset : {0., 1., -1.}) {
            seeds.back() = static_cast<double>(index) + offset;
            if (seeds.back() < 0 || seeds.back() >= length) continue;
            if (std::find(basis->times.begin(), basis->times.end(), seeds.back()) !=
                basis->times.end()) continue;
            auto fit = trial.fit(trace, seeds, errors);
            if (!acceptPileup(fit, seeds, length, cfg, sign)) continue;
            fitter = std::move(trial);
            best = std::move(fit);
            basis = &best;
            added = true;
            break;
        }
        if (!added) break;
    }
    return best;
}

bool retrySingle(TemplateFitter& fitter, const std::vector<double>& trace,
                 TemplateFitter::Output& fit, const FinderOptions& cfg,
                 double noise, double chi2Limit) {
    validate(cfg);
    if (!std::isfinite(chi2Limit) || chi2Limit <= 0)
        throw std::invalid_argument("chi2Limit must be finite and positive");
    if (!fit.converged || fit.times.size() != 1 || cfg.maxPulses < 2) return false;
    if (!std::isfinite(fit.chi2))
        throw std::invalid_argument("the single-pulse fit is missing fit quality");
    if (fit.chi2 <= chi2Limit) return false;

    const auto n = trace.size();
    if (!std::isfinite(noise) || noise <= 0)
        throw std::invalid_argument("noise must be finite and positive");
    if (fit.model.size() != n || fit.residuals.size() != n || fit.scales.size() != 1)
        throw std::invalid_argument("use the same trace as the original search");
    if (!std::all_of(trace.begin(), trace.end(), [](double v) { return std::isfinite(v); }))
        throw std::invalid_argument("expected finite samples");
    if (n <= 5) return false;
    for (std::size_t i = 0; i < n; ++i) {
        const double y = fit.model[i] + noise * fit.residuals[i];
        const double tolerance = std::max(1e-8, 1e-10 * std::max(std::abs(trace[i]), std::abs(y)));
        if (!std::isfinite(y) || std::abs(trace[i] - y) > tolerance)
            throw std::invalid_argument("trace or noise does not match the original search");
    }

    const double sign = cfg.negativePolarity ? -1.0 : 1.0;
    const auto extreme = cfg.negativePolarity ? std::min_element(trace.begin(), trace.end())
                                              : std::max_element(trace.begin(), trace.end());
    const double peak = static_cast<double>(extreme - trace.begin());
    const double length = static_cast<double>(n);
    if (sign * (*extreme) <= sign * cfg.peakCutoff || sign * fit.scales.front() <= 0 ||
        peak <= cfg.wiggleRoom || peak + cfg.wiggleRoom >= length) return false;

    double strongest = cfg.residualCutoff;
    std::size_t candidate = n;
    for (std::size_t i = 0; i < n; ++i) {
        const double distance = std::abs(static_cast<double>(i) - peak);
        if (distance == 0 || distance < cfg.deadTime) continue;
        const double height = sign * fit.residuals[i] * noise;
        if (height > strongest) {
            strongest = height;
            candidate = i;
        }
    }
    if (candidate == n) return false;

    // Re-anchor the primary at its raw extremum for this one additional fit.
    const std::vector<double> seeds{peak, static_cast<double>(candidate)};
    auto trial = fitter;
    auto alternative = trial.fit(trace, seeds, noise);
    if (!acceptPileup(alternative, seeds, length, cfg, sign) || alternative.chi2 > chi2Limit)
        return false;
    fit = std::move(alternative);
    fitter = std::move(trial);
    return true;
}

}  // namespace pulsefit
