#pragma once

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pulsefit::cli {
using Vector = std::vector<double>;

inline double number(const std::string& s, const std::string& context) {
    std::istringstream in(s);
    double x;
    if (!(in >> x) || !(in >> std::ws).eof() || !std::isfinite(x))
        throw std::invalid_argument(context + " expected a finite number, got '" + s + "'");
    return x;
}

inline std::size_t count(const std::string& s, const std::string& context) {
    std::size_t n{};
    auto result = std::from_chars(s.data(), s.data() + s.size(), n);
    if (result.ec != std::errc() || result.ptr != s.data() + s.size() || !n)
        throw std::invalid_argument(context + " needs a positive integer");
    return n;
}

inline Vector split(const std::string& s, const std::string& context) {
    Vector values;
    std::size_t pos = 0;
    for (;;) {
        const auto end = s.find(',', pos);
        values.push_back(number(s.substr(pos, end - pos), context));
        if (end == std::string::npos) return values;
        pos = end + 1;
    }
}

struct Trace { Vector time, value, sigma; };

inline Trace readTrace(const std::string& path, bool contiguous = true,
                       double noise = 1.0, bool explicitNoise = false) {
    std::ifstream file;
    if (path != "-") {
        file.open(path);
        if (!file) throw std::runtime_error("cannot open " + path);
    }
    auto& input = path == "-" ? std::cin : file;
    Trace data;
    std::string line;
    std::size_t columns = 0, lineNumber = 0;
    while (std::getline(input, line)) {
        ++lineNumber;
        if (lineNumber == 1 && line.compare(0, 3, "\xef\xbb\xbf") == 0) line.erase(0, 3);
        const auto start = line.find_first_not_of(" \t\r");
        if (start == std::string::npos || line[start] == '#') continue;
        line = line.substr(start, line.find_last_not_of(" \t\r") - start + 1);
        if (!columns && (line == "value" || line == "time,value" || line == "time,value,sigma")) {
            columns = 1 + std::count(line.begin(), line.end(), ',');
            continue;
        }
        const auto context = path + ":" + std::to_string(lineNumber);
        const auto row = split(line, context);
        if (!columns) columns = row.size();
        if (columns != row.size() || columns > 3)
            throw std::invalid_argument(context + " expected consistent rows with 1 to 3 fields");
        if (columns == 3 && explicitNoise)
            throw std::invalid_argument("use either --noise or a sigma column");
        const double x = columns == 1 ? static_cast<double>(data.time.size()) : row[0];
        if (!data.time.empty() && !(x > data.time.back()))
            throw std::invalid_argument(context + " sample times must increase");
        if (contiguous && !data.time.empty() &&
            std::abs((x - data.time.front()) - static_cast<double>(data.time.size())) > 1e-8)
            throw std::invalid_argument(context + " expected unit steps for training or automatic search");
        if (columns == 3 && row[2] <= 0)
            throw std::invalid_argument(context + " expected positive sigma");
        data.time.push_back(x);
        data.value.push_back(row[columns == 1 ? 0 : 1]);
        data.sigma.push_back(columns == 3 ? row[2] : noise);
    }
    if (input.bad() || data.time.empty()) throw std::runtime_error(path + ": empty or unreadable trace");
    return data;
}
}  // namespace pulsefit::cli
