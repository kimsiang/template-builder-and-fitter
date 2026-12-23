#include "pulsefit/TemplateIO.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void check(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

void writeFile(const std::string& path, const std::string& contents) {
    std::ofstream file(path);
    file << contents;
    file.close();
    check(file.good(), "cannot write temporary test file");
}

void expectFailure(const std::string& path, std::size_t points = 100) {
    try {
        pulsefit::loadTemplate(path, points);
    } catch (const std::runtime_error& ex) {
        check(std::string(ex.what()).find(path) != std::string::npos,
              "template error lacks input path");
        return;
    }
    throw std::runtime_error("accepted an invalid template");
}

void testMasterSpline(const std::string& path) {
    const auto t = pulsefit::loadTemplate(path);
    check(t.values.size() == 50000, "unexpected grid size");
    check(t.tMin == -20.5 && t.tMax == 79.4, "wrong template limits");
    // Checked independently using the raw fPoly coefficients in fitTemplate.root.
    check(std::abs(t.values.front() - 1.2886721741519451e-05) < 1e-15, "first knot");
    check(std::abs(t.values[10000] - 0.31124388415004245) < 1e-13, "rising edge");
    check(std::abs(t.values[10260] - 0.3233531251360886) < 1e-13, "peak");
    check(std::abs(t.values[20000] + 0.012318077357044797) < 1e-13, "undershoot");
    check(std::abs(t.values.back() - 6.467644469473333e-06) < 1e-15, "last knot");
    expectFailure(path, 1);
}

void testCustomTemplates(const std::string& path) {
    expectFailure(path);
    writeFile(path, "# custom grid\r\ntime,value\r\n-0.1, 1.2\r\n 0,2\n\n0.1, 3.4\n");
    const auto grid = pulsefit::loadTemplate(path, 123);
    check(grid.values == std::vector<double>{1.2, 2, 3.4} &&
          grid.tMin == -0.1 && grid.tMax == 0.1, "sampled grid changed");
    writeFile(path, "0,1\n1,2");
    check(pulsefit::loadTemplate(path).values.size() == 2, "headerless grid");

    // x^3 on nonuniform knots. The final row marks the end of the last interval.
    writeFile(path, "0,0,0,0,1\n1,1,3,3,1\n3,27,27,9,1\n");
    const auto cubic = pulsefit::loadTemplate(path, 7);
    check(cubic.values == std::vector<double>{0, 0.125, 1, 3.375, 8, 15.625, 27},
          "nonuniform spline evaluation");

    for (const auto* bad : {"", "x,y,b,c,d\n", "0,1", "0,1\n0,2", "0,1\n-1,2",
                            "0,1\n1,2\n3,3", "0,1\n1,2,3", "0,1\n1,NaN",
                            "0,1\n1,2!", "0,1\n1,", "0,1,2\n1,2,3",
                            "x,y,b,c,d\n0,0,0,0,1\n1,1,3,3", "0,0,0,0,1e308\n2,1,2,3,4"}) {
        writeFile(path, bad);
        expectFailure(path);
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3 || std::ifstream(argv[2])) {
        std::cerr << "Expected masterSpline.csv and an unused temporary filename\n";
        return 2;
    }
    try {
        testMasterSpline(argv[1]);
        testCustomTemplates(argv[2]);
        check(std::remove(argv[2]) == 0, "could not remove temporary file");
    } catch (const std::exception& ex) {
        std::remove(argv[2]);
        std::cerr << ex.what() << '\n';
        return 1;
    }
}
