#ifndef LAMPS_PARAMETER_MANAGER_HH
#define LAMPS_PARAMETER_MANAGER_HH

#include <cmath>
#include <filesystem>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

class LAMPSParameterManager {
public:
    // Get() defers conversion until the caller's destination type is known.
    struct Value {
        std::string text;
        std::string location;

        operator std::string() const { return text; }

        template<class T, std::enable_if_t<std::is_arithmetic_v<T>, int> = 0>
        operator T() const
        {
            if constexpr (std::is_same_v<T,bool>) {
                if (text=="true" || text=="1") return true;
                if (text=="false" || text=="0") return false;
                throw std::runtime_error(location + ": expected true, false, 1 or 0");
            }
            T result{};
            std::istringstream input(text);
            if (!(input >> result) || !input.eof() ||
                (std::is_unsigned_v<T> && text.front() == '-') ||
                (std::is_floating_point_v<T> && !std::isfinite(result))) {
                const char* expected = std::is_integral_v<T> ? "integer" : "number";
                throw std::runtime_error(location + ": expected " + expected + ", got '" + text + "'");
            }
            return result;
        }
    };

    class Parameters {
    public:
        explicit Parameters(std::string name) : name_(std::move(name)) {}
        bool Has(const std::string& key) const { return values_.count(key) != 0; }
        const Value& Get(const std::string& key) const;

        // Use Get<double>("Bz") for expressions without a destination type.
        template<class T>
        T Get(const std::string& key) const { return Get(key); }

    private:
        friend class LAMPSParameterManager;
        std::string name_;
        std::map<std::string, Value> values_;
    };

    struct TPCDiffusion {
        double readoutZ = -600.;  // mm, upstream
        double transverse = 0.120, longitudinal = 0.300; // mm/sqrt(cm)
        std::string mode = "single"; // legacy configurations
        double wValue = 26.5; // eV per electron
        int electronThreshold = 0; // inclusive minimum per smeared pad hit
        bool UsesElectrons() const { return mode == "electrons"; }
    };

    struct GeometryParameters : Parameters {
        GeometryParameters() : Parameters("GEOM") {}
        double TPCClusterZInterval() const; // mm
        TPCDiffusion Diffusion() const;
    };
    struct GeneratorParameters : Parameters {
        GeneratorParameters() : Parameters("GENERATOR") {}
        std::string Mode() const;
    };
    struct FieldParameters : Parameters {
        FieldParameters() : Parameters("FIELD") {}
    };

    GeometryParameters GEOM;
    GeneratorParameters GENERATOR;
    FieldParameters FIELD;

    struct RunSettings {
        long seed;
        std::string summary;
    };

    // An empty path selects param/config.conf. Sub-files are relative to the manifest.
    // Apply run-local SECTION.Key overrides before publishing the parameters.
    using Overrides = std::map<std::string,std::string>;
    void Load(const std::filesystem::path& config = {}, Overrides overrides = {});
    // Validate the inputs required by LAMPSMC before publishing the new parameters.
    RunSettings LoadForRun(const std::filesystem::path& config = {});
    const Parameters* FindSection(const std::string& name) const;
    const Parameters& Section(const std::string& name) const;

private:
    std::map<std::string, Parameters> extra_;
};

extern LAMPSParameterManager gParamManager;

#endif
