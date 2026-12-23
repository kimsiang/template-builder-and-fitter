#include <pulsefit/TemplateBuilder.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pulsefit {
namespace {
using Vector = std::vector<double>;
struct Pulse {
    double phase = 0;
    Vector samples;
    double noise = 0;
};

void validate(const BuilderOptions& o) {
    if (o.baselineSamples < 2 || o.preSamples < 2 || o.postSamples < 2 || o.phaseBins == 0)
        throw std::invalid_argument("need at least two samples per window and one phase bin");
    const auto limit = (Vector().max_size() - 1) / 100;
    if (o.preSamples > limit || o.postSamples > limit - o.preSamples ||
        o.baselineSamples > Vector().max_size() || o.phaseBins > Vector().max_size())
        throw std::invalid_argument("calibration dimensions too large");
    if (!std::isfinite(o.minSnr) || !std::isfinite(o.minHeight) || o.minSnr < 0 || o.minHeight < 0)
        throw std::invalid_argument("height and SNR cuts must be finite and nonnegative");
    if ((o.clipMin && !std::isfinite(*o.clipMin)) || (o.clipMax && !std::isfinite(*o.clipMax)) ||
        (o.clipMin && o.clipMax && *o.clipMin >= *o.clipMax))
        throw std::invalid_argument("invalid clipping limits");
    if (o.timing != "cdf" && o.timing != "parabolic")
        throw std::invalid_argument("timing must be cdf or parabolic");
}

// Compensate for cancellation between the pulse and its undershoot.
double sum(Vector::const_iterator first, Vector::const_iterator last) {
    double total = 0, correction = 0;
    for (; first != last; ++first) {
        const double x = *first, next = total + x;
        correction += std::abs(total) >= std::abs(x) ? (total - next) + x : (x - next) + total;
        total = next;
    }
    return total + correction;
}

const char* select(const Vector& adc, const BuilderOptions& o, Pulse& peak) {
    const auto k = o.preSamples, length = k + o.postSamples + 1;
    if (adc.size() < length + o.baselineSamples) return "too_short";
    const auto low = std::min_element(adc.begin(), adc.end());
    const auto high = std::max_element(adc.begin(), adc.end());
    if (*low == *high) return "flat";
    if ((o.clipMin && *low <= *o.clipMin) || (o.clipMax && *high >= *o.clipMax)) return "clipped";
    const auto index = static_cast<std::size_t>((o.negativePolarity ? low : high) - adc.begin());
    if (index < k + o.baselineSamples || index >= adc.size() - o.postSamples) return "edge";

    const auto start = adc.begin() + (index - k);
    const auto baseline = start - o.baselineSamples;
    const double pedestal = sum(baseline, start) / o.baselineSamples;
    long double ss = 0;
    for (auto p = baseline; p != start; ++p) {
        const long double delta = static_cast<long double>(*p) - pedestal;
        ss += delta * delta;
    }
    peak.noise = static_cast<double>(std::sqrt(ss / o.baselineSamples));
    if (!std::isfinite(peak.noise)) throw std::invalid_argument("baseline arithmetic overflow");
    auto& y = peak.samples;
    y.resize(length);
    for (std::size_t j = 0; j < length; ++j) {
        y[j] = o.negativePolarity ? pedestal - start[j] : start[j] - pedestal;
        if (!std::isfinite(y[j])) throw std::invalid_argument("pedestal subtraction overflow");
    }
    const double height = y[k];
    if (height <= 0 || height < std::max(o.minHeight, o.minSnr * peak.noise)) return "weak";
    if (y[k+1] == height && y[k+2] == height) return "flat_peak";

    // Search outwards for a second lobe after an intervening valley.
    for (bool left : {true, false}) {
        double valley = height;
        const auto extent = left ? k : o.postSamples;
        for (std::size_t j = 1; j <= extent; ++j) {
            const double v = y[left ? k-j : k+j];
            valley = std::min(valley, v);
            if (v > 0.30 * height && v - valley > std::max(0.15 * height, 5 * peak.noise))
                return "pileup";
        }
    }
    const double area = sum(y.begin(), y.end());
    if (!std::isfinite(area)) throw std::invalid_argument("pulse integral overflow");
    if (area <= 0) return "nonpositive_integral";
    const double left = height - y[k-1], right = height - y[k+1];
    if (!std::isfinite(left + right)) throw std::invalid_argument("peak curvature overflow");
    if (left + right <= 0) return "flat_peak";
    peak.phase = o.timing == "cdf" ? 2 / std::acos(-1.0) * std::atan2(left, right)
                                   : 0.5 * (left - right) / (left + right);
    for (double& value : y) {
        value /= area;
        if (!std::isfinite(value)) throw std::invalid_argument("pulse normalization overflow");
    }
    return nullptr;
}

// Assign mid-ranks to tied pseudo-times. Use integer arithmetic at bin edges.
std::vector<std::size_t> binPhases(std::vector<Pulse>& pulses, const BuilderOptions& o) {
    const auto n = pulses.size();
    const bool cdf = o.timing == "cdf";
    if (cdf && n < o.phaseBins)
        throw std::invalid_argument("insufficient phase coverage for CDF timing, use fewer bins");
    if (cdf && o.phaseBins > std::numeric_limits<std::size_t>::max() / (2*n))
        throw std::invalid_argument("too many pulses and phase bins for rank calculation");
    std::sort(pulses.begin(), pulses.end(), [](const Pulse& a, const Pulse& b) {
        return a.phase < b.phase;
    });
    std::vector<std::size_t> counts(o.phaseBins);
    for (std::size_t first = 0; first < n;) {
        std::size_t end = first + 1;
        while (end < n && pulses[end].phase == pulses[first].phase) ++end;
        std::size_t slot;
        if (cdf) {
            const auto rank = first + end;
            const double phase = static_cast<double>(rank) / (2*n) - 0.5;
            for (auto i = first; i < end; ++i) pulses[i].phase = phase;
            slot = rank * o.phaseBins / (2*n);
        } else {
            slot = static_cast<std::size_t>((pulses[first].phase + 0.5) * o.phaseBins);
            slot = std::min(slot, o.phaseBins - 1);
        }
        counts[slot] += end - first;
        first = end;
    }
    const auto filled = counts.size() - std::count(counts.begin(), counts.end(), 0u);
    if (cdf && filled < std::min<std::size_t>(3, o.phaseBins))
        throw std::invalid_argument("insufficient phase coverage for CDF timing, try parabolic");
    return counts;
}

struct NaturalSpline {
    Vector x, y, curvature;

    NaturalSpline(const std::vector<Pulse>& pulses, const TemplateBuild& result) {
        // Average each lag in each occupied phase bin, trimming 10% at either end.
        std::vector<std::pair<double, double>> knots;
        std::size_t first = 0;
        for (auto count : result.phaseCounts) {
            if (!count) continue;
            Vector column(count);
            for (std::size_t j = 0; j < count; ++j) column[j] = pulses[first+j].phase;
            const double phase = sum(column.begin(), column.end()) / count;
            const auto cut = count / 10;
            for (std::size_t lag = 0; lag < pulses.front().samples.size(); ++lag) {
                for (std::size_t j = 0; j < count; ++j) column[j] = pulses[first+j].samples[lag];
                std::sort(column.begin(), column.end());
                const double mean = sum(column.begin()+cut, column.end()-cut) / (count - 2*cut);
                knots.emplace_back(result.shape.tMin + lag - phase, mean);
            }
            first += count;
        }
        std::sort(knots.begin(), knots.end());
        for (const auto& knot : knots) {
            if (!x.empty() && knot.first <= x.back())
                throw std::invalid_argument("degenerate calibration grid, check sampling phases");
            x.push_back(knot.first);
            y.push_back(knot.second);
        }
        // Tridiagonal second-derivative solve with zero endpoint curvature.
        const auto n = x.size();
        Vector upper(n);
        curvature.resize(n);
        for (std::size_t i = 1; i+1 < n; ++i) {
            const double a = x[i] - x[i-1], b = x[i+1] - x[i];
            const double change = (y[i+1] - y[i])/b - (y[i] - y[i-1])/a;
            const double pivot = 2*(a+b) - a*upper[i-1];
            upper[i] = b / pivot;
            curvature[i] = (6*change - a*curvature[i-1]) / pivot;
        }
        for (auto i = n-2; i > 0; --i) curvature[i] -= upper[i] * curvature[i+1];
    }

    Vector sample(double start, double stop, std::size_t steps) const {
        Vector values(steps+1);
        std::size_t i = 0;
        for (std::size_t j = 0; j <= steps; ++j) {
            const double t = start + j*(stop-start)/steps;
            if (t < x.front() || t > x.back()) continue;
            while (i+2 < x.size() && x[i+1] < t) ++i;
            const double dx = x[i+1] - x[i], b = (t - x[i])/dx, a = 1-b;
            const double correction = (a*(a*a-1)*curvature[i] + b*(b*b-1)*curvature[i+1])
                                    * (dx*dx) / 6;
            values[j] = a*y[i] + b*y[i+1] + correction;
            if (!std::isfinite(values[j])) throw std::invalid_argument("interpolation overflow");
        }
        return values;
    }
};
}  // namespace

double TemplateBuild::area() const {
    const auto& values = shape.values;
    if (values.size() < 2) return 0;
    const double step = (shape.tMax - shape.tMin) / (values.size() - 1);
    return step * (sum(values.begin(), values.end()) - 0.5 * (values.front() + values.back()));
}

TemplateBuild buildTemplate(const std::vector<Vector>& traces, const BuilderOptions& options) {
    validate(options);
    TemplateBuild result{};
    std::vector<Pulse> pulses;
    for (std::size_t i = 0; i < traces.size(); ++i) {
        Pulse pulse;
        try {
            for (double v : traces[i])
                if (!std::isfinite(v)) throw std::invalid_argument("nonfinite sample");
            if (const char* reason = select(traces[i], options, pulse)) ++result.rejected[reason];
            else pulses.push_back(std::move(pulse));
        } catch (const std::invalid_argument& e) {
            throw std::invalid_argument("trace " + std::to_string(i) + ": " + e.what());
        }
    }
    if (pulses.empty()) {
        std::ostringstream msg;
        msg << "no usable calibration pulses";
        for (const auto& cut : result.rejected) msg << " " << cut.first << "=" << cut.second;
        throw std::invalid_argument(msg.str());
    }
    result.accepted = pulses.size();
    result.phaseCounts = binPhases(pulses, options);
    Vector noise;
    for (const auto& p : pulses) noise.push_back(p.noise);
    std::sort(noise.begin(), noise.end());
    result.medianNoise = 0.5*noise[(noise.size()-1)/2] + 0.5*noise[noise.size()/2];

    auto& shape = result.shape;
    shape.tMin = -static_cast<double>(options.preSamples);
    shape.tMax = static_cast<double>(options.postSamples);
    const auto steps = (options.preSamples + options.postSamples) * 100;
    const NaturalSpline spline(pulses, result);
    const auto first = spline.sample(shape.tMin, shape.tMax, steps);
    const auto peak = std::max_element(first.begin(), first.end()) - first.begin();
    result.peakOffset = (static_cast<double>(peak) + 100*shape.tMin)/100;
    if (std::abs(result.peakOffset) > 1)
        throw std::invalid_argument("unstable template peak, check isolation and polarity");
    shape.values = spline.sample(shape.tMin + result.peakOffset, shape.tMax + result.peakOffset, steps);
    shape.values.front() = shape.values.back() = 0;
    const double integral = sum(shape.values.begin(), shape.values.end()) * 0.01;
    if (!std::isfinite(integral) || integral <= 0)
        throw std::invalid_argument("invalid integrated template, check calibration window");
    for (double& v : shape.values) {
        v /= integral;
        if (!std::isfinite(v)) throw std::invalid_argument("template normalization overflow");
    }
    return result;
}
}  // namespace pulsefit
