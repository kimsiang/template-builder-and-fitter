#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace pulsefit {

struct TemplateData {
    std::vector<double> values;  // Uniform grid, no normalization applied.
    double tMin;                 // Time at values.front().
    double tMax;                 // Time at values.back().
};

// Load a time,value grid or resample TSpline3 x,y,b,c,d knots from CSV.
// The points argument affects spline files only. Headers are optional.
// Invalid files and read errors throw std::runtime_error.
TemplateData loadTemplate(const std::string& path, std::size_t points = 50000);

}  // namespace pulsefit
