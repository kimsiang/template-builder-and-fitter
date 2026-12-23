#include <pulsefit/PulseFinder.hpp>
#include <pulsefit/TemplateIO.hpp>

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using pulsefit::FinderOptions;
using pulsefit::TemplateFitter;
using pulsefit::findPulses;
using pulsefit::retrySingle;

void check(bool value, const char* message) {
    if (!value) throw std::runtime_error(message);
}

template<class F>
void invalid(F test) {
    try { test(); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("invalid finder input was accepted");
}

void checkPulse(const TemplateFitter::Output& result, std::size_t i, double time, double scale) {
    check(result.converged && i < result.times.size(), "pulse not found");
    check(std::abs(result.times.at(i) - time) < 0.002, "wrong time or pulse order");
    check(std::abs(result.scales.at(i) - scale) < 0.1, "wrong signed scale");
}

void exercise(TemplateFitter& fitter) {
    std::vector<double> single, pair, inverted, errors, close, triple;
    for (int i = 0; i < 110; ++i) {
        const double main = 1000 * fitter.evaluate(i - 32.35);
        const double early = 240 * fitter.evaluate(i - 16.42);
        single.push_back(-1800 + main);
        pair.push_back(-1800 + main + early);
        inverted.push_back(-1450 - main - early);
        errors.push_back(40 + i % 3);
        close.push_back(single.back() + 750 * fitter.evaluate(i - 35.95));
        triple.push_back(pair.back() + 500 * fitter.evaluate(i - 37.45));
    }
    auto out = findPulses(fitter, single);
    check(out.times.size() == 1 && out.ndof == single.size() - 3, "single pulse ndof");
    checkPulse(out, 0, 32.35, 1000);

    // The secondary exceeds 10 ADC but its normalized residual is below 10.
    out = findPulses(fitter, pair, {}, 100.0);
    check(out.times.size() == 2 && out.ndof == pair.size() - 5, "pileup ndof");
    checkPulse(out, 0, 32.35, 1000);
    checkPulse(out, 1, 16.42, 240);
    check(std::abs(out.pedestal + 1800) < 0.01, "wrong pedestal");

    // This close pair pulls the single-pulse time more than one sample
    // from the raw peak. The fixed-time probe restores a usable seed.
    out = findPulses(fitter, close);
    check(out.times.size() == 2, "close pair");
    checkPulse(out, 0, 32.35, 1000);
    checkPulse(out, 1, 35.95, 750);
    out = findPulses(fitter, triple);
    check(out.times.size() == 3 && out.ndof == triple.size() - 7, "third pulse");
    checkPulse(out, 0, 32.35, 1000);
    checkPulse(out, 1, 37.45, 500);
    checkPulse(out, 2, 16.42, 240);

    FinderOptions cfg;
    cfg.negativePolarity = true;
    out = findPulses(fitter, inverted, cfg, errors);
    check(out.times.size() == 2, "negative pileup");
    checkPulse(out, 0, 32.35, -1000);
    checkPulse(out, 1, 16.42, -240);

    cfg = {};
    cfg.maxPulses = 1;
    const auto one = findPulses(fitter, pair, cfg);
    check(one.converged && one.times.size() == 1, "pulse cap");
    const auto covariance = fitter.covariance();
    cfg.maxPulses = 8;
    cfg.ratioCutoff = 0.8;
    out = findPulses(fitter, pair, cfg);
    check(out.converged && out.times == one.times, "scale ratio veto");
    check(out.residuals == fitter.getResiduals() && fitter.covariance() == covariance,
          "rejected candidate changed the accepted fit diagnostics");

    // Start with a deliberately underfit trace. A vetoed second start must
    // preserve both the original single and its diagnostics.
    for (const bool negative : {false, true}) {
        const auto& trace = negative ? inverted : pair;
        cfg = {};
        cfg.negativePolarity = negative;
        cfg.maxPulses = 1;
        auto retry = findPulses(fitter, trace, cfg, 1.65);
        check(retry.converged && retry.chi2 > 5, "underfit single required for retry");
        check(!retrySingle(fitter, trace, retry, cfg, 1.65), "retry ignored pulse cap");
        const auto before = retry;
        const auto cov = fitter.covariance();
        cfg.maxPulses = 2;
        cfg.ratioCutoff = 0.8;
        check(!retrySingle(fitter, trace, retry, cfg, 1.65), "retry ignored ratio cut");
        invalid([&]{ retrySingle(fitter, trace, retry, cfg, 1.0); });
        invalid([&]{ retrySingle(fitter, trace, retry, cfg, 1.65, 0); });
        check(retry.times == before.times && retry.scales == before.scales &&
              fitter.getResiduals() == before.residuals && fitter.covariance() == cov,
              "rejected retry changed the original fit");
        cfg.ratioCutoff = 0.025;
        check(retrySingle(fitter, trace, retry, cfg, 1.65), "retry missed pair");
        checkPulse(retry, 0, 32.35, negative ? -1000 : 1000);
        checkPulse(retry, 1, 16.42, negative ? -240 : 240);
        check(retry.chi2 <= 5 && retry.residuals == fitter.getResiduals() &&
              fitter.covariance().size() == 5, "accepted retry diagnostics");
        check(!retrySingle(fitter, trace, retry, cfg, 1.65), "retry repeated on pair");
    }

    // The largest residual is at the original extremum. With dead time
    // disabled, the second seed must still be at a distinct sample.
    cfg = {};
    cfg.deadTime = 0;
    cfg.maxPulses = 2;
    auto distorted = single;
    for (std::size_t i = 0; i < single.size(); ++i)
        distorted[i] += 90 * fitter.evaluate(i - 55.2);
    distorted[32] += 55;
    out = findPulses(fitter, distorted, cfg);
    check(out.converged && out.times.size() == 2 && std::abs(out.times[1] - 55.2) < 0.02,
          "zero dead time must not reuse the primary seed");

    // The raw maximum can be on the weaker pulse when the signals overlap.
    cfg = {};
    cfg.ratioCutoff = 1.0;
    auto laterPrimary = single;
    for (std::size_t i = 0; i < single.size(); ++i)
        laterPrimary[i] += 950 * fitter.evaluate(i - 35.45);
    out = findPulses(fitter, laterPrimary, cfg);
    checkPulse(out, 0, 35.45, 950);
    checkPulse(out, 1, 32.35, 1000);
    check(findPulses(fitter, pair, cfg).times.size() == 1, "relative scale boundary");

    cfg = {};
    cfg.deadTime = 3.75;  // close pair separated by just 3.6
    check(findPulses(fitter, close, cfg).times.size() == 1, "dead time veto");
    cfg.deadTime = 200.5;
    check(findPulses(fitter, pair, cfg).times.size() == 1, "empty residual search");
    cfg = {};
    cfg.scaleCutoff = 2000;
    out = findPulses(fitter, pair, cfg);
    check(!out.converged && out.status == "no_accepted_fit" && out.times.empty(),
          "failed scale cut");
    check(fitter.getResiduals().empty(), "rejected scale left diagnostics");
    check(findPulses(fitter, pair).converged, "finder failed after rejection");
    cfg = {};
    cfg.peakCutoff = -1400;
    check(findPulses(fitter, single, cfg).status == "below_peak_cutoff", "raw peak cut");
    check(fitter.getResiduals().empty(), "peak cut left diagnostics from a previous trace");
    check(findPulses(fitter, {9, 0, 1, 1, 1, 1}).status == "peak_near_edge", "edge");
    check(findPulses(fitter, {2, 2, 2, 2}).status == "flat_trace", "constant trace");
    check(findPulses(fitter, {}).status == "too_few_samples", "empty trace");

    const auto local = fitter.fit(single, 32.);
    check(local.converged, "local-clock reference");
    for (double origin : {0x1p42, -0x1p42}) {
        std::vector<double> ticks;
        for (std::size_t i = 0; i < single.size(); ++i) ticks.push_back(origin + i);
        const auto shifted = fitter.discontiguousFit(single, ticks, origin + 32);
        check(shifted.converged && shifted.iterations == local.iterations &&
              shifted.times[0] == origin + local.times[0] &&
              std::abs(shifted.scales[0] - local.scales[0]) < 1e-9 &&
              std::abs(shifted.chi2 - local.chi2) < 1e-12, "large clock offset");
    }
    check(!fitter.fit(single, std::vector<double>{32., 32. + 1e-11}).converged,
          "nearly coincident seeds must fail");

    const auto oldLimit = fitter.getMaxIterations();
    fitter.setMaxIterations(0);
    check(!findPulses(fitter, pair).converged && fitter.getMaxIterations() == 0,
          "fixed-time probe reported success or changed fitter settings");
    fitter.setMaxIterations(oldLimit);

    invalid([&]{ findPulses(fitter, pair, {}, 0.0); });
    invalid([&]{ findPulses(fitter, pair, {}, std::vector<double>{1}); });
    errors.front() = std::numeric_limits<double>::quiet_NaN();
    invalid([&]{ findPulses(fitter, pair, {}, errors); });
    cfg.deadTime = -1;
    invalid([&]{ findPulses(fitter, pair, cfg); });
    cfg = {};
    cfg.maxPulses = 0;
    invalid([&]{ findPulses(fitter, pair, cfg); });
}
}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 2, "usage: test_finder masterSpline.csv");
        const auto shape = pulsefit::loadTemplate(argv[1]);
        TemplateFitter fitter(shape.values, shape.tMin, shape.tMax);
        exercise(fitter);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "test_finder: " << error.what() << '\n';
        return 1;
    }
}
