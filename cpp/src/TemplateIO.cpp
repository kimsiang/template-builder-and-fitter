#include "pulsefit/TemplateIO.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace pulsefit {
namespace {

using Row = std::array<double, 5>;  // x, y, b, c, d (last three unused for sampled grids)

std::string trim(const std::string& text) {
    const auto begin = text.find_first_not_of(" \t\r");
    if (begin == std::string::npos) return {};
    return text.substr(begin, text.find_last_not_of(" \t\r") - begin + 1);
}

std::vector<Row> readRows(const std::string& path, bool& spline) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open template: " + path);

    std::vector<Row> rows;
    std::size_t columns = 0;
    std::size_t lineNumber = 0;
    std::string line;
    while (std::getline(file, line)) {
        ++lineNumber;
        line = trim(line);
        if (line.empty() || line.front() == '#') continue;
        const auto where = path + ":" + std::to_string(lineNumber) + ": ";
        if (!columns) {
            if (line.compare(0, 4, "root") == 0) {
                throw std::runtime_error(where + "use the exported spline CSV or convert via python3 -m tools.export_spline");
            }
            if (line == "time,value" || line == "x,y,b,c,d") {
                columns = line == "time,value" ? 2 : 5;
                continue;
            }
            columns = 1 + std::count(line.begin(), line.end(), ',');
            if (columns != 2 && columns != 5) {
                throw std::runtime_error(where + "expected time,value or x,y,b,c,d");
            }
        }

        std::istringstream input(line);
        input.imbue(std::locale::classic());
        Row row{};
        for (std::size_t i = 0; i < columns; ++i) {
            char comma;
            if ((i && (!(input >> comma) || comma != ',')) ||
                !(input >> row[i]) || !std::isfinite(row[i])) {
                throw std::runtime_error(where + "expected " + std::to_string(columns) +
                                         " finite comma-separated numbers");
            }
        }
        if (!(input >> std::ws).eof()) {
            throw std::runtime_error(where + "unexpected data after last field");
        }
        if (!rows.empty() && row[0] <= rows.back()[0]) {
            throw std::runtime_error(where + "template times must increase strictly");
        }
        rows.push_back(row);
    }
    if (file.bad()) throw std::runtime_error("failed reading template: " + path);
    if (rows.size() < 2) throw std::runtime_error(path + ": at least two data rows required");
    spline = columns == 5;
    return rows;
}

}  // namespace

TemplateData loadTemplate(const std::string& path, std::size_t points) {
    bool spline = false;
    const auto rows = readRows(path, spline);
    TemplateData out{{}, rows.front()[0], rows.back()[0]};
    if (!spline) points = rows.size();
    if (points < 2) throw std::runtime_error(path + ": need at least two spline samples");
    const double step = (out.tMax - out.tMin) / static_cast<double>(points - 1);
    if (!std::isfinite(step) || step <= 0 || !std::isfinite(1.0 / step)) {
        throw std::runtime_error(path + ": invalid template spacing");
    }
    out.values.reserve(points);
    if (!spline) {
        // Allow roundoff in decimal times without accepting gaps in the input grid.
        const double origin = std::max(std::abs(out.tMin), std::abs(out.tMax));
        const double ulp = std::nextafter(origin, std::numeric_limits<double>::infinity()) - origin;
        const double tolerance = std::min(step * 0.25, 1e-8 * step + ulp);
        for (std::size_t i = 0; i < points; ++i) {
            const double offset = rows[i][0] - out.tMin;
            if (std::abs(offset - static_cast<double>(i) * step) > tolerance) {
                throw std::runtime_error(path + ": time,value template must be evenly spaced");
            }
            out.values.push_back(rows[i][1]);
        }
        return out;
    }

    // Match the stored spline's evaluation grid. The final knot defines the
    // upper limit, so even at xmax we evaluate the last *interval*.
    std::size_t interval = 0;
    double previous = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < points; ++i) {
        const double x = out.tMin + static_cast<double>(i) * step;
        if (!std::isfinite(x) || x <= previous)
            throw std::runtime_error(path + ": unresolved spline grid spacing");
        previous = x;
        while (interval + 2 < rows.size() && x > rows[interval + 1][0]) ++interval;
        const auto& knot = rows[interval];
        const double dx = x - knot[0];
        const double y = knot[1] + dx * (knot[2] + dx * (knot[3] + dx * knot[4]));
        if (!std::isfinite(y)) throw std::runtime_error(path + ": non-finite spline evaluation");
        out.values.push_back(y);
    }
    return out;
}

}  // namespace pulsefit
