#include <pulsefit/TemplateBuilder.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using pulsefit::BuilderOptions;
using pulsefit::buildTemplate;
using Trace = std::vector<double>;
using Traces = std::vector<Trace>;

void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class F> void rejects(F action, const char* message) {
    try { action(); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error(message);
}

double profile(double t) {
    constexpr double width = 1.6;
    return std::exp(-0.5*(t/width)*(t/width)) / (std::sqrt(2*std::acos(-1.0))*width);
}

Trace pulse(double time, double area = 1200) {
    Trace result(144);
    for (std::size_t i = 0; i < result.size(); ++i)
        result[i] = 900 + area*profile(i - time);
    return result;
}

Traces train(int count, int sign = 1) {
    Traces result;
    for (int i = 0; i < count; ++i) {
        const double phase = (i + 0.5)/count - 0.5;
        result.push_back(pulse(40 + i%7 + phase, sign*(1200 + 40*(i%13))));
    }
    return result;
}

void testPolarity() {
    for (int sign : {1, -1}) {
        BuilderOptions o;
        o.negativePolarity = sign < 0;
        const auto build = buildTemplate(train(240, sign), o);
        check(build.accepted == 240 && build.rejected.empty(), "clean calibration rejected");
        check(build.phaseCounts == std::vector<std::size_t>(10, 24), "unequal phase coverage");
        const auto& shape = build.shape;
        check(shape.tMin == -12 && shape.tMax == 68 && shape.values.size() == 8001, "grid");
        check(shape.values.front() == 0 && shape.values.back() == 0, "endpoints");
        check(std::abs(build.area() - 1) < 1e-12, "normalization");
        for (int i = -320; i <= 320; i += 160)
            check(std::abs(shape.values[1200+i] - profile(i*0.01)) < 0.005, "shape mismatch");
    }
}

void testTiming() {
    // Mid-ranks on exact CDF bin edges go in the upper bin.
    const auto pulses = train(15);
    auto doubled = pulses;
    doubled.insert(doubled.end(), pulses.begin(), pulses.end());
    const auto once = buildTemplate(pulses);
    const auto twice = buildTemplate(doubled);
    for (std::size_t i = 0; i < 10; ++i) {
        check(once.phaseCounts.at(i) == 1+i%2, "CDF bin edge");
        check(twice.phaseCounts.at(i) == 2*(1+i%2), "CDF tied group split");
    }
    check(twice.shape.values == once.shape.values, "duplicating all pulses changed template");
    rejects([] { buildTemplate(train(9)); }, "insufficient coverage");
    rejects([] { buildTemplate(Traces(20, pulse(40))); }, "phase-locked CDF");

    BuilderOptions o;
    o.timing = "parabolic";
    o.preSamples = 9;
    o.postSamples = 25;
    const auto tie = pulse(40.5);
    auto plateau = tie;
    plateau[42] = plateau[41];
    const auto build = buildTemplate({tie, plateau}, o);
    check(build.accepted == 1 && build.rejected.at("flat_peak") == 1, "plateau selection");
    check(build.phaseCounts.back() == 1 && build.shape.values.size() == 3401, "custom window");
    check(build.shape.tMin == -9 && build.shape.tMax == 25, "custom support");
}

void testCuts() {
    auto traces = train(100);
    const auto expected = buildTemplate(traces);
    auto pileup = pulse(40);
    for (std::size_t i = 0; i < pileup.size(); ++i) pileup[i] += 700*profile(i-56.);
    auto noisy = pulse(42, 150);
    for (std::size_t i = 0; i < noisy.size(); ++i) noisy[i] += i%2 ? 10 : -10;
    traces.insert(traces.end(), {Trace(144, 900), pulse(0), pulse(143), pulse(41, 40),
                                 pulse(38, 4000), noisy, Trace(50), pileup});
    BuilderOptions o;
    o.minHeight = 20;
    o.clipMax = 1500;
    const auto build = buildTemplate(traces, o);
    const std::map<std::string, std::size_t> counts = {
        {"flat",1}, {"edge",2}, {"weak",2}, {"clipped",1}, {"too_short",1}, {"pileup",1}};
    check(build.accepted == 100 && build.rejected == counts, "wrong rejection counts");
    check(build.shape.values == expected.shape.values, "rejected traces shifted calibration");

    rejects([] { buildTemplate({}); }, "empty calibration");
    rejects([] { buildTemplate({{std::numeric_limits<double>::infinity()}}); }, "invalid ADC");
    auto huge = Trace(144, 1e308);
    huge[40] = 1.1e308;
    rejects([&] { buildTemplate({huge}); }, "overflow");
    o.clipMin = 1500;
    rejects([&] { buildTemplate(traces, o); }, "invalid clipping bounds");
    o = {};
    o.postSamples = 1;
    rejects([&] { buildTemplate(traces, o); }, "short tail");
    o = {};
    o.preSamples = std::numeric_limits<std::size_t>::max();
    rejects([&] { buildTemplate(traces, o); }, "window overflow");
    o = {};
    o.timing = "unknown";
    rejects([&] { buildTemplate(traces, o); }, "unknown timing");
}
}  // namespace

int main() try {
    testPolarity();
    testTiming();
    testCuts();
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
