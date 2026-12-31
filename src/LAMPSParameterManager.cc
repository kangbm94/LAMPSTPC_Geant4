#include "LAMPSParameterManager.hh"
#include "LAMPSPadGeometry.hh"

#include <fstream>
#include <iomanip>
#include <utility>

LAMPSParameterManager gParamManager;

namespace {
const std::filesystem::path defaultConfig{"param/config.conf"};
using Table = std::map<std::string, LAMPSParameterManager::Value>;

Table ReadFile(const std::filesystem::path& path, bool manifest = false)
{
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open " + path.string());

    Table entries;
    std::string line;
    unsigned lineNumber = 0;
    while (std::getline(file, line)) {
        ++lineNumber;
        std::istringstream row(line);
        std::string key, value;
        if (!(row >> key) || key.front() == '#') continue;

        const auto where = path.string() + ":" + std::to_string(lineNumber);
        if (!(row >> std::quoted(value))) {
            throw std::runtime_error(where + ": missing or invalid value for " + key);
        }
        row >> std::ws;
        if (!row.eof() && row.peek() != '#') {
            throw std::runtime_error(where + ": unexpected text after " + key +
                                     " (quote values containing spaces)");
        }
        if (manifest && entries.empty() && key == "KEY" && value == "filename") continue;
        if (!entries.emplace(key, LAMPSParameterManager::Value{value, where + " " + key}).second) {
            throw std::runtime_error(where + ": duplicate key " + key);
        }
    }
    if (file.bad()) throw std::runtime_error("Cannot read " + path.string());
    return entries;
}
} // namespace

const LAMPSParameterManager::Value&
LAMPSParameterManager::Parameters::Get(const std::string& key) const
{
    const auto it = values_.find(key);
    if (it == values_.end()) throw std::runtime_error("Missing parameter " + name_ + "." + key);
    return it->second;
}

const LAMPSParameterManager::Parameters*
LAMPSParameterManager::FindSection(const std::string& name) const
{
    if (name == "GEOM") return &GEOM;
    if (name == "GENERATOR") return &GENERATOR;
    if (name == "FIELD") return &FIELD;
    const auto it = extra_.find(name);
    return it == extra_.end() ? nullptr : &it->second;
}

const LAMPSParameterManager::Parameters&
LAMPSParameterManager::Section(const std::string& name) const
{
    if (const auto* section = FindSection(name)) return *section;
    throw std::runtime_error("Unknown parameter section " + name);
}

void LAMPSParameterManager::Load(const std::filesystem::path& filename, Overrides overrides)
{
    const auto config = filename.empty() ? defaultConfig : filename;
    const auto manifest = ReadFile(config, true);
    if (manifest.empty()) throw std::runtime_error(config.string() + ": no parameter files");

    // Publish only after all files have been read successfully.
    LAMPSParameterManager next;
    for (const auto& [name, file] : manifest) {
        if (file.text.empty()) throw std::runtime_error(file.location + ": empty filename");
        auto values = ReadFile(config.parent_path() / file.text);
        for (auto& [key,value] : values) {
            if (overrides.empty()) break;
            const auto it = overrides.find(name+"."+key);
            if (it == overrides.end()) continue;
            value = {it->second, "--set " + it->first};
            overrides.erase(it);
        }
        if (name == "GEOM") next.GEOM.values_ = std::move(values);
        else if (name == "GENERATOR") next.GENERATOR.values_ = std::move(values);
        else if (name == "FIELD") next.FIELD.values_ = std::move(values);
        else next.extra_.try_emplace(name, name).first->second.values_ = std::move(values);
    }
    if (!overrides.empty()) throw std::runtime_error("Unknown override " + overrides.begin()->first);
    *this = std::move(next);
}

double LAMPSParameterManager::GeometryParameters::TPCClusterZInterval() const
{
    // Older geometry files predate TPC clustering.
    if (!Has("TPCClusterZInterval")) return 5.0;
    const auto& value = Get("TPCClusterZInterval");
    const double interval = value;
    if (interval <= 0.) throw std::runtime_error(value.location + ": expected a positive interval in mm");
    return interval;
}

LAMPSParameterManager::TPCDiffusion
LAMPSParameterManager::GeometryParameters::Diffusion() const
{
    TPCDiffusion d;
    if (Has("TPCSmearingMode")) {
        const auto& mode = Get("TPCSmearingMode");
        if (mode.text != "single" && mode.text != "electrons")
            throw std::runtime_error(mode.location + ": expected single or electrons");
        d.mode = mode.text;
    }
    if (Has("TPCElectronThreshold")) {
        const auto& threshold = Get("TPCElectronThreshold");
        d.electronThreshold = threshold;
        if (d.electronThreshold < 0)
            throw std::runtime_error(threshold.location + ": expected a nonnegative electron count");
    }
    if (Has("TPCWValue")) {
        const auto& value = Get("TPCWValue");
        d.wValue = value;
        if (d.wValue <= 0.)
            throw std::runtime_error(value.location + ": expected positive energy in eV");
    }
    if (Has("TPCReadoutZ")) d.readoutZ = Get<double>("TPCReadoutZ");
    auto coefficient = [&](const char* key, double fallback) {
        if (!Has(key)) return fallback;
        const auto& value = Get(key);
        const double width = value;
        if (width < 0.) throw std::runtime_error(value.location + ": expected nonnegative diffusion");
        return width;
    };
    d.transverse = coefficient("TPCDiffusionT", d.transverse);
    d.longitudinal = coefficient("TPCDiffusionL", d.longitudinal);
    return d;
}

std::string LAMPSParameterManager::GeneratorParameters::Mode() const
{
    if (!Has("Mode")) return "pion";
    const auto& mode = Get("Mode");
    if (mode.text == "spherical") return "pion"; // Original random-pion mode.
    if (mode.text == "pion" || mode.text == "proton" || mode.text == "mixed" ||
        mode.text == "mixed_ions" || mode.text == "xi" || mode.text == "single") return mode.text;
    throw std::runtime_error(mode.location + ": expected pion, proton, mixed, mixed_ions, xi or single");
}

LAMPSParameterManager::RunSettings
LAMPSParameterManager::LoadForRun(const std::filesystem::path& filename)
{
    const auto config = filename.empty() ? defaultConfig : filename;
    LAMPSParameterManager next;
    next.Load(config);
    const int padConfig = next.GEOM.Get("PadConfig");
    const double interval = next.GEOM.TPCClusterZInterval();
    const auto diffusion = next.GEOM.Diffusion();
    const double bz = next.FIELD.Get("Bz");
    const auto mode = next.GENERATOR.Mode();
    const long seed = next.GENERATOR.Get("Seed");

    std::ostringstream summary;
    summary << "Loaded " << config.string() << "  PadConfig=" << padConfig
            << "  radi=" << lamps_pad::innerRadius << " mm  TPCClusterZInterval=" << interval
            << " mm  TPCReadoutZ=" << diffusion.readoutZ << " mm"
            << "  TPCDiffusionT=" << diffusion.transverse
            << "  TPCDiffusionL=" << diffusion.longitudinal << " mm/sqrt(cm)"
            << "  TPCSmearingMode=" << diffusion.mode << "  TPCWValue=" << diffusion.wValue << " eV"
            << "  TPCElectronThreshold=" << diffusion.electronThreshold
            << "  Bz=" << bz << " T"
            << "  ConfiguredMode=" << mode;
    *this = std::move(next);
    return {seed, summary.str()};
}
