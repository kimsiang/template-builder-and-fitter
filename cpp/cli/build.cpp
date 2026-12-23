#include "Waveform.hpp"
#include <pulsefit/TemplateBuilder.hpp>

#include <cctype>
#include <filesystem>
#include <iomanip>
#include <set>

namespace {
namespace fs = std::filesystem;
using namespace pulsefit::cli;

struct Args {
    std::vector<fs::path> inputs;
    fs::path output;
    pulsefit::BuilderOptions settings;
    bool force = false;
};

void help() {
    std::cout << R"(Usage: templateBuilder-cpp INPUT ... -o TEMPLATE.csv [OPTIONS]
Provide a directory of isolated-pulse CSVs or individual waveform files.
Each waveform has value, time,value or time,value,sigma columns. Times
must be consecutive sample numbers. The training summary goes to stdout.

  --negative            select downward pulses
  --timing METHOD       cdf (default) or parabolic
  --baseline-samples N  samples before the pulse window (default 16)
  --pre-samples N       pulse window before peak (default 12)
  --post-samples N      pulse window after peak (default 68)
  --phase-bins N        sub-sample bins (default 10)
  --min-snr X           minimum signal-to-noise ratio (default 8)
  --min-height X        minimum pulse height in ADC counts (default 0)
  --clip-min X          reject any value at or below X
  --clip-max X          reject any value at or above X
  --force               replace an existing output, never a training input
)";
}

bool csv(const fs::path& path) {
    auto ext = path.extension().string();
    for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return ext == ".csv";
}

Args parse(int argc, char** argv) {
    Args a;
    auto& o = a.settings;
    for (int i = 1; i < argc; ++i) {
        const std::string flag = argv[i];
        auto value = [&]() -> std::string {
            if (++i >= argc) throw std::invalid_argument("missing argument for " + flag);
            return argv[i];
        };
        if (flag == "-o" || flag == "--output") a.output = value();
        else if (flag == "--negative") o.negativePolarity = true;
        else if (flag == "--force") a.force = true;
        else if (flag == "--timing") o.timing = value();
        else if (flag == "--baseline-samples") o.baselineSamples = count(value(), flag);
        else if (flag == "--pre-samples") o.preSamples = count(value(), flag);
        else if (flag == "--post-samples") o.postSamples = count(value(), flag);
        else if (flag == "--phase-bins") o.phaseBins = count(value(), flag);
        else if (flag == "--min-snr") o.minSnr = number(value(), flag);
        else if (flag == "--min-height") o.minHeight = number(value(), flag);
        else if (flag == "--clip-min") o.clipMin = number(value(), flag);
        else if (flag == "--clip-max") o.clipMax = number(value(), flag);
        else if (!flag.empty() && flag.front() != '-') a.inputs.emplace_back(flag);
        else throw std::invalid_argument("unknown option " + flag);
    }
    if (a.inputs.empty() || !csv(a.output))
        throw std::invalid_argument("supply waveform paths and -o TEMPLATE.csv (see --help)");
    if (fs::is_symlink(a.output) || (fs::exists(a.output) && !fs::is_regular_file(a.output)))
        throw std::invalid_argument("choose a regular output file");
    if (fs::exists(a.output) && !a.force)
        throw std::invalid_argument("output already exists, use --force to replace it");
    return a;
}

bool isTemplate(const fs::path& path) {
    std::ifstream stream(path);
    std::string line;
    while (std::getline(stream, line)) {
        if (line.compare(0, 3, "\xef\xbb\xbf") == 0) line.erase(0, 3);
        const auto pos = line.find_first_not_of(" \t\r");
        if (pos == std::string::npos) continue;
        if (line[pos] != '#') break;
        if (line.substr(pos, line.find_last_not_of(" \t\r") - pos + 1) == "# PulseFit template")
            return true;
    }
    return false;
}

std::vector<Vector> training(const Args& args) {
    std::set<fs::path> inputs;
    std::vector<fs::path> linked;
    auto add = [&](const fs::path& path, bool fromDirectory) {
        if (!fs::is_regular_file(path))
            throw std::invalid_argument("expected a waveform file at " + path.string());
        if (isTemplate(path)) {
            if (fromDirectory) return;
            throw std::invalid_argument("template supplied as training data: " + path.string());
        }
        if (fs::exists(args.output) && fs::equivalent(args.output, path))
            throw std::invalid_argument("refusing to replace a waveform input");
        if (fs::hard_link_count(path) > 1) {
            for (const auto& prior : linked) if (fs::equivalent(prior, path)) return;
            linked.push_back(path);
        }
        inputs.insert(fs::canonical(path));
    };
    for (const auto& path : args.inputs) {
        if (fs::is_directory(path)) {
            for (const auto& f : fs::directory_iterator(path))
                if (f.is_regular_file() && csv(f.path())) add(f.path(), true);
        } else add(path, false);
    }
    if (inputs.empty()) throw std::invalid_argument("no raw waveform CSVs found");
    std::vector<Vector> traces;
    for (const auto& path : inputs) traces.push_back(readTrace(path.string()).value);
    return traces;
}

std::string summary(const pulsefit::TemplateBuild& result, const pulsefit::BuilderOptions& o) {
    std::ostringstream out;
    out << std::setprecision(17) << std::boolalpha
        << "{\"accepted\":" << result.accepted << ",\"rejected\":{";
    std::size_t n = result.accepted;
    for (const auto& [reason, count] : result.rejected) {
        if (n != result.accepted) out << ',';
        out << '"' << reason << "\":" << count;
        n += count;
    }
    out << "},\"input_traces\":" << n << ",\"phase_counts\":[";
    for (std::size_t i = 0; i < result.phaseCounts.size(); ++i)
        out << (i ? "," : "") << result.phaseCounts[i];
    out << "],\"area\":" << result.area() << ",\"peak_offset\":" << result.peakOffset
        << ",\"median_noise\":" << result.medianNoise << ",\"t_min\":" << result.shape.tMin
        << ",\"t_max\":" << result.shape.tMax << ",\"points\":" << result.shape.values.size()
        << ",\"settings\":{\"negative_polarity\":" << o.negativePolarity
        << ",\"baseline_samples\":" << o.baselineSamples << ",\"pre_samples\":" << o.preSamples
        << ",\"post_samples\":" << o.postSamples << ",\"phase_bins\":" << o.phaseBins
        << ",\"min_snr\":" << o.minSnr << ",\"min_height\":" << o.minHeight
        << ",\"timing\":\"" << o.timing << "\",\"clip_min\":";
    if (o.clipMin) out << *o.clipMin; else out << "null";
    out << ",\"clip_max\":";
    if (o.clipMax) out << *o.clipMax; else out << "null";
    out << "}}";
    return out.str();
}

void save(const Args& a, const pulsefit::TemplateData& shape, const std::string& metadata) {
    // The temporary directory is created exclusively on the output filesystem.
    const auto dir = a.output.parent_path() / (a.output.filename().string() + ".partial");
    if (!fs::create_directory(dir)) throw std::runtime_error("output path busy: " + dir.string());
    const auto tmp = dir / "template.csv";
    try {
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(tmp);
        // A space after each comma also keeps metadata readable by older CSV readers.
        out << "# PulseFit template\n# ";
        for (char c : metadata) {
            out << c;
            if (c == ',') out << ' ';
        }
        out << "\ntime,value\n" << std::setprecision(17);
        const double step = (shape.tMax - shape.tMin) / (shape.values.size() - 1);
        for (std::size_t i = 0; i < shape.values.size(); ++i)
            out << shape.tMin + i * step << ',' << shape.values[i] << '\n';
        out.close();
        if (a.force) fs::rename(tmp, a.output);
        else {
            fs::create_hard_link(tmp, a.output);  // Never replace a concurrent writer's file.
            fs::remove(tmp);
        }
        fs::remove(dir);
    } catch (...) {
        std::error_code ec;
        fs::remove(tmp, ec);
        fs::remove(dir, ec);
        throw;
    }
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc == 1 || (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h"))) {
        help();
        return argc == 1 ? 2 : 0;
    }
    const auto args = parse(argc, argv);
    const auto result = pulsefit::buildTemplate(training(args), args.settings);
    const auto metadata = summary(result, args.settings);
    save(args, result.shape, metadata);
    std::cout << metadata << '\n';
} catch (const std::exception& e) {
    std::cerr << "templateBuilder-cpp: " << e.what() << '\n';
    return 2;
}
