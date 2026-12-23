// Standalone implementation of the TemplateFitter algorithm by Aaron Fienberg.
// See README.md for the original conventions and numerical safeguards.
#include <pulsefit/TemplateFitter.hpp>

#include <algorithm>
#include <limits>
#include <numeric>
#include <utility>

#ifdef PULSEFIT_USE_EIGEN
#include <Eigen/Core>
#endif

namespace pulsefit {
namespace {
using Vector = std::vector<double>;
using Matrix = std::vector<Vector>;

bool finite(const Vector& v) {
    return std::all_of(v.begin(), v.end(), [](double x) { return std::isfinite(x); });
}

#ifdef PULSEFIT_USE_EIGEN
// Map one contiguous waveform at a time. The public API owns std::vectors
// with no special alignment requirement.
Eigen::Map<const Eigen::VectorXd> samples(const Vector& v) {
    return Eigen::Map<const Eigen::VectorXd>(v.data(), static_cast<Eigen::Index>(v.size()));
}

double dot(const Vector& x, const Vector& y) {
    return samples(x).dot(samples(y));
}

void predict(const Matrix& t, const Vector& b, const Vector& y, Vector& model, Vector& residual) {
    const auto n = static_cast<Eigen::Index>(y.size());
    Eigen::Map<Eigen::VectorXd> fitted(model.data(), n), pulls(residual.data(), n);
    fitted = b[0] * samples(t[0]);
    for (std::size_t i = 1; i < t.size(); ++i) fitted += b[i] * samples(t[i]);
    pulls = samples(y) - fitted;
}
#else
double dot(const Vector& x, const Vector& y) {
    return std::inner_product(x.begin(), x.end(), y.begin(), 0.0);
}

void predict(const Matrix& t, const Vector& b, const Vector& y, Vector& model, Vector& residual) {
    for (std::size_t j = 0; j < y.size(); ++j) {
        double value = 0;
        for (std::size_t i = 0; i < t.size(); ++i) value += t[i][j] * b[i];
        model[j] = value;
        residual[j] = y[j] - value;
    }
}
#endif

Vector differentiate(const Vector& y, double step) {
    Vector dy(y.size());
    dy.front() = (y[1] - y.front()) / step;
    for (std::size_t i = 1; i + 1 < y.size(); ++i)
        dy[i] = (y[i + 1] - y[i - 1]) / (2 * step);
    dy.back() = (y.back() - y[y.size() - 2]) / step;
    return dy;
}

// Tiny dense systems (one row per parameter). Gaussian elimination with
// scaled partial pivoting also permits indefinite Newton blocks. A singular
// system is a fit failure, never a successful zero step.
bool linearSolve(const Matrix& original, Vector& rhs) {
    Matrix a = original;
    const std::size_t n = a.size();
    const double tol = 64 * std::numeric_limits<double>::epsilon() * static_cast<double>(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (!finite(a[i]) || !std::isfinite(rhs[i])) return false;
        double norm = 0;
        for (double x : a[i]) norm = std::max(norm, std::abs(x));
        if (norm == 0) return false;
        for (double& x : a[i]) x /= norm;
        rhs[i] /= norm;
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(a[i][k]) > std::abs(a[pivot][k])) pivot = i;
        if (!(std::abs(a[pivot][k]) > tol)) {
            // Different template units can make an entire column tiny.
            // Test rank loss relative to that column before elimination.
            double column = 0;
            for (const auto& row : original) {
                double norm = 0;
                for (double x : row) norm = std::max(norm, std::abs(x));
                column = std::max(column, std::abs(row[k]) / norm);
            }
            if (!(std::abs(a[pivot][k]) > tol * column)) return false;
        }
        std::swap(a[k], a[pivot]);
        std::swap(rhs[k], rhs[pivot]);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = a[i][k] / a[k][k];
            for (std::size_t j = k + 1; j < n; ++j) a[i][j] -= f * a[k][j];
            rhs[i] -= f * rhs[k];
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t k = i + 1; k < n; ++k) rhs[i] -= a[i][k] * rhs[k];
        rhs[i] /= a[i][i];
    }
    return finite(rhs);
}

// A tiny Newton step can also mean a stationary point with negative curvature.
// Require H = L L^T with positive pivots before computing H^-1 = L^-T L^-1.
// Compare pivots to their own diagonal to accommodate different parameter units.
bool invertPositiveDefinite(Matrix h, Matrix& inverse) {
    const auto n = h.size();
    const double tol = 64 * std::numeric_limits<double>::epsilon() * static_cast<double>(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (!(h[i][i] > 0) || !finite(h[i])) return false;
        for (std::size_t j = 0; j <= i; ++j) {
            double pivot = h[i][j];
            for (std::size_t k = 0; k < j; ++k) pivot -= h[i][k] * h[j][k];
            if (i == j) {
                if (!std::isfinite(pivot) || !(pivot > tol * h[i][i])) return false;
                h[i][i] = std::sqrt(pivot);
            } else {
                h[i][j] = pivot / h[j][j];
            }
        }
    }
    Matrix columns(n, Vector(n));  // columns of L^-1
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = j; i < n; ++i) {
            double x = i == j ? 1.0 : 0.0;
            for (std::size_t k = j; k < i; ++k) x -= h[i][k] * columns[j][k];
            columns[j][i] = x / h[i][i];
        }
        for (std::size_t i = 0; i <= j; ++i) {
            const double x = dot(columns[i], columns[j]);
            if (!std::isfinite(x) || (i == j && x <= 0)) return false;
            inverse[j][i] = inverse[i][j] = x;
        }
    }
    return true;
}
}  // namespace

struct TemplateFitter::Shape {
    Vector values, d1, d2;
    double lo, hi, density;

    void sample(double t, double& y, double& dy, double& ddy) const {
        // The source treats both endpoints as outside the open fit window.
        if (!(lo < t && t < hi)) {
            y = dy = ddy = 0.0;
            return;
        }
        const double pos = (t - lo) * density;
        const auto i = std::min(static_cast<std::size_t>(pos), values.size() - 2);
        const double fraction = pos - static_cast<double>(i);
        auto interpolate = [&](const Vector& v) {
            return v[i] + (v[i + 1] - v[i]) * fraction;
        };
        y = interpolate(values);
        dy = interpolate(d1);
        ddy = interpolate(d2);
    }
};

TemplateFitter::TemplateFitter(int nPulses, int nSamples) {
    if (nPulses < 0 || nSamples < 0) throw std::invalid_argument("negative dimensions");
    residuals_.reserve(static_cast<std::size_t>(nSamples));
    covariance_.reserve(2 * static_cast<std::size_t>(nPulses) + 1);
}

TemplateFitter::TemplateFitter(const Vector& values, double lo, double hi) {
    setTemplate(values, lo, hi);
}

void TemplateFitter::setTemplate(const Vector& values, double lo, double hi) {
    if (values.size() < 2 || !finite(values) || !(hi > lo) || !std::isfinite(hi - lo))
        throw std::invalid_argument("expected a finite uniform grid with increasing limits");
    const auto intervals = static_cast<double>(values.size() - 1);
    const double step = (hi - lo) / intervals;
    const double density = intervals / (hi - lo);
    if (!(step > 0) || !std::isfinite(density))
        throw std::invalid_argument("template spacing is out of range");
    auto shape = std::make_shared<Shape>();
    shape->values = values;
    shape->d1 = differentiate(values, step);
    shape->d2 = differentiate(shape->d1, step);
    if (!finite(shape->d1) || !finite(shape->d2))
        throw std::invalid_argument("nonfinite template derivatives");
    shape->lo = lo;
    shape->hi = hi;
    shape->density = density;
    shape_ = std::move(shape);
    clearDiagnostics();
}

std::size_t TemplateFitter::getNTemplatePoints() const {
    return shape_ ? shape_->values.size() : 0;
}

double TemplateFitter::evaluate(double t) const {
    if (!shape_) throw std::logic_error("set a template first");
    if (!std::isfinite(t)) throw std::invalid_argument("nonfinite time");
    double y, dy, ddy;
    shape_->sample(t, y, dy, ddy);
    return y;
}

void TemplateFitter::setAccuracy(double value) {
    if (!std::isfinite(value) || value <= 0)
        throw std::invalid_argument("accuracy must be positive and finite");
    accuracy_ = value;
}

void TemplateFitter::clearDiagnostics() {
    residuals_.clear();
    covariance_.clear();
}

const Matrix& TemplateFitter::covariance() const {
    if (covariance_.empty()) throw std::logic_error("no covariance available");
    return covariance_;
}

double TemplateFitter::getCovariance(int i, int j) const {
    return covariance().at(i).at(j);
}

TemplateFitter::Output TemplateFitter::solve(const Vector& trace, const Vector& times,
                                             const Vector& guesses, const Vector& errors) {
    clearDiagnostics();
    const std::size_t n = trace.size(), k = guesses.size();
    if (!shape_) throw std::logic_error("set a template before fitting");
    if (!k || n < 4 || k > (n - 2) / 2)
        throw std::invalid_argument("require at least one pulse and N > 2*pulses + 1");
    if (errors.size() != n || !finite(trace) || !finite(times) || !finite(guesses))
        throw std::invalid_argument("check trace, times, guesses and sigma count");
    // Remove large clock origins before iterating. Otherwise rounding an
    // absolute timestamp can erase a sub-sample update and stall the fit.
    double origin = 0;
    if (!times.empty()) {
        for (std::size_t j = 1; j < n; ++j)
            if (times[j] <= times[j-1])
                throw std::invalid_argument("sample times must strictly increase");
        origin = times.front() > 0 ? times.front() : std::min(0., times.back());
    }
    Vector x(n), w(n), y(n);
    for (std::size_t j = 0; j < n; ++j) {
        x[j] = times.empty() ? static_cast<double>(j) : times[j] - origin;
        if (!std::isfinite(errors[j]) || errors[j] <= 0)
            throw std::invalid_argument("sigma must be finite and positive");
        w[j] = 1.0 / errors[j];
        y[j] = trace[j] * w[j];
    }
    if (!finite(w) || !finite(y)) throw std::invalid_argument("weighted inputs overflow");
    const std::size_t dim = 2 * k + 1;
    Output out;
    out.times = guesses;
    for (double& time : out.times) time -= origin;
    if (!finite(out.times)) throw std::invalid_argument("relative time guesses overflow");
    out.ndof = n - dim;
    auto failure = [&](const std::string& reason) {
        Output failed;
        failed.status = reason;
        failed.iterations = out.iterations;
        failed.ndof = out.ndof;
        return failed;
    };
    if (std::all_of(trace.begin(), trace.end(), [&](double v) { return v == trace.front(); }))
        return failure("flat_trace");

    Matrix t(k + 1, Vector(n)), d(k, Vector(n)), dd(k, Vector(n));
    t[k] = w;
    Matrix linear(k + 1, Vector(k + 1)), timing(k, Vector(k));
    Vector b(k + 1), residual(n), steps(k);
    out.model.resize(n);
    for (;;) {
        ++out.iterations;
        for (std::size_t i = 0; i < k; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                shape_->sample(x[j] - out.times[i], t[i][j], d[i][j], dd[i][j]);
                t[i][j] *= w[j];
                d[i][j] *= w[j];
                dd[i][j] *= w[j];
            }
        }
        // Weighted amplitudes and common pedestal at the current times.
        for (std::size_t i = 0; i <= k; ++i) {
            b[i] = dot(t[i], y);
            for (std::size_t j = 0; j <= i; ++j)
                linear[i][j] = linear[j][i] = dot(t[i], t[j]);
        }
        if (!linearSolve(linear, b)) return failure("singular_linear_system");
        predict(t, b, y, out.model, residual);
        if (!finite(residual)) return failure("nonfinite_fit");
        if (out.iterations > maxIterations_) {
            out.status = "iteration_limit";
            break;
        }
        // Newton step for times only, retaining the second derivative term.
        for (std::size_t i = 0; i < k; ++i) {
            steps[i] = -b[i] * dot(d[i], residual);
            for (std::size_t j = 0; j <= i; ++j)
                timing[i][j] = timing[j][i] = b[i] * dot(d[i], d[j]) * b[j];
            timing[i][i] -= b[i] * dot(dd[i], residual);
        }
        if (!linearSolve(timing, steps)) return failure("singular_time_system");
        if (std::all_of(steps.begin(), steps.end(),
                        [&](double dt) { return std::abs(dt) < accuracy_; })) {
            out.converged = true;
            out.status = "ok";
            break;
        }
        for (std::size_t i = 0; i < k; ++i) out.times[i] += steps[i];
        if (!finite(out.times)) return failure("nonfinite_fit");
    }
    out.chi2 = dot(residual, residual) / static_cast<double>(out.ndof);
    if (!std::isfinite(out.chi2)) return failure("nonfinite_fit");
    for (double& time : out.times) time += origin;
    if (!finite(out.times)) return failure("nonfinite_fit");
    // Reconstruct directly to avoid losing small predictions when subtracting
    // nearly equal ADC and unweighted residual values at low-weight outliers.
    for (std::size_t j = 0; j < n; ++j) out.model[j] /= w[j];
    if (!finite(out.model)) return failure("nonfinite_fit");
    out.scales.assign(b.begin(), b.begin() + k);
    out.pedestal = b[k];
    out.residuals = residual;
    residuals_ = std::move(residual);
    if (!out.converged) return out;

    // Invert the full Hessian, including correlations with the common pedestal.
    Matrix h(dim, Vector(dim)), inv(dim, Vector(dim));
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t j = 0; j < k; ++j) h[i][j] = timing[i][j];
        for (std::size_t j = 0; j <= k; ++j)
            h[i][j + k] = h[j + k][i] = -b[i] * dot(d[i], t[j]);
    }
    for (std::size_t i = 0; i <= k; ++i)
        for (std::size_t j = 0; j <= k; ++j) h[i + k][j + k] = linear[i][j];
    if (!invertPositiveDefinite(std::move(h), inv)) {
        clearDiagnostics();
        return failure("non_minimum");
    }
    covariance_ = std::move(inv);
    return out;
}

}  // namespace pulsefit
