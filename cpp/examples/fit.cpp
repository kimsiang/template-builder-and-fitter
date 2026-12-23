// Build with CMake or link this file to the installed PulseFit::PulseFit target.
#include <pulsefit/PulseFinder.hpp>
#include <pulsefit/TemplateIO.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

int main(int argc, char** argv) try {
    const auto shape = pulsefit::loadTemplate(argc > 1 ? argv[1] : "data/templates/masterSpline.csv");
    pulsefit::TemplateFitter fitter(shape.values, shape.tMin, shape.tMax);

    // Replace this synthetic waveform with ADC samples from your DAQ.
    std::vector<double> trace;
    for (int i = 0; i < 128; ++i) {
        trace.push_back(125.0 + 1600.0 * fitter.evaluate(i - 28.25)
                              + 630.0 * fitter.evaluate(i - 33.65));
    }
    const double sigma = 1.65;
    const auto fit = fitter.fit(trace, std::vector<double>{28, 34}, sigma);
    // With unknown multiplicity use pulsefit::findPulses(fitter, trace, {}, sigma).
    if (!fit.converged) {
        std::cerr << fit.status << '\n';
        return 1;
    }
    std::cout << std::setprecision(8);
    for (std::size_t i = 0; i < fit.times.size(); ++i) {
        std::cout << "pulse " << i + 1 << "   time " << fit.times[i] << " +/- "
                  << std::sqrt(fitter.covariance()[i][i]) << " samples   scale "
                  << fit.scales[i] << '\n';
    }
    std::cout << "pedestal " << fit.pedestal << "   reduced chi2 " << fit.chi2 << '\n';
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
}
