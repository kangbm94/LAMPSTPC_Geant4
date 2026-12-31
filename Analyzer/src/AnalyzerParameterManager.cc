#include "AnalyzerParameterManager.hh"
#include "TPCParticleID.hh"
#include "TEnum.h"
#include "TEnumConstant.h"
#include "TString.h"

namespace analyzer {
namespace {
int PaletteId(const LAMPSParameterManager::Value& value)
{
    const TString name(value.text);
    if (name.EqualTo("default",TString::kIgnoreCase)) return 0;
    // Resolve only palettes defined by the installed ROOT version.
    auto* palettes=TEnum::GetEnum("EColorPalette");
    if (!palettes) throw std::runtime_error("ROOT EColorPalette is unavailable");
    for (auto* item : *palettes->GetConstants()) {
        const auto* entry=static_cast<const TEnumConstant*>(item);
        const int id=entry->GetValue();
        if (name.EqualTo(entry->GetName(),TString::kIgnoreCase) ||
            value.text==std::to_string(id)) return id;
    }
    throw std::runtime_error(value.location+": unknown VISUAL.Palette '"+value.text+
                             "'. Use default, a ROOT palette name or its ID (e.g. kRainBow or 55)");
}
}

void AnalyzerParameterManager::Load(const std::filesystem::path& config, const Overrides& overrides)
{
    // Use the Geant4 manifest parser and its file/line diagnostics. In
    // particular, sub-files follow the manifest even when launched elsewhere.
    LAMPSParameterManager files;
    files.Load(config,overrides);
    auto get = [&](const char* section, const char* key) -> const auto& {
        return files.Section(section).Get(key);
    };
    auto flag = [&](const char* key) { return files.Section("TRACKING").Get<bool>(key); };
    auto number = [&](const char* section, const char* key, bool allowZero=false) {
        const auto value = get(section,key);
        const double n = value;
        if (n<0 || (!allowZero && n==0))
            throw std::runtime_error(value.location+(allowZero ? ": expected a nonnegative value" :
                                                                ": expected a positive value"));
        return n;
    };

    AnalyzerParameterManager p{};
    p.bz = files.FIELD.Get("Bz");
    p.method = get("TRACKING","Method").text;
    p.source = get("TRACKING","Source").text;
    p.workers = get("TRACKING","Workers");
    p.clustering.maxZSpan = number("TRACKING","MaxZSpan",true);
    p.clustering.crossSectors = flag("CrossSectors");
    p.secondary = flag("SecondarySearch");
    p.fit.adaptive = flag("AdaptiveResolution");
    p.fit.resolution = number("TRACKING","Resolution");
    p.fit.readoutZ = get("TRACKING","ReadoutZ");
    p.recover = flag("PropagationSearch");
    const auto& tracking=files.Section("TRACKING");
    if (tracking.Has("DEdxScale")) p.fit.dEdxScale=number("TRACKING","DEdxScale");
    if (tracking.Has("BadClusterRemoval")) p.removal.enabled=flag("BadClusterRemoval");
    if (tracking.Has("MaxClusterPull")) p.removal.maxPull=number("TRACKING","MaxClusterPull");
    p.propagation.extension = number("TRACKING","Extension",true);
    p.propagation.xyTolerance = number("TRACKING","XYTolerance");
    p.propagation.zTolerance = number("TRACKING","ZTolerance");
    p.includeAssigned = flag("IncludeAssigned");
    p.energyLoss = get("TRACKING","EnergyLossCorrection").text;
    // Preserve the original P20 meaning of boolean settings in older manifests.
    if (p.energyLoss=="true" || p.energyLoss=="1") p.energyLoss="kalman";
    if (p.energyLoss=="false" || p.energyLoss=="0") p.energyLoss="off";
    if (p.energyLoss!="genfit" && p.energyLoss!="kalman" && p.energyLoss!="off")
        throw std::runtime_error("TRACKING.EnergyLossCorrection must be genfit, kalman or off");
    p.mass = number("TRACKING","MassGeV",true);
    if (tracking.Has("GenfitGeometry")) {
        const auto& path=tracking.Get("GenfitGeometry").text;
        if (path!="off") {
            const auto base=overrides.count("TRACKING.GenfitGeometry")
                ? std::filesystem::current_path() : config.parent_path();
            p.genfit.geometry=std::filesystem::absolute(base/path).lexically_normal().string();
        }
    }
    if (p.energyLoss=="genfit" && p.genfit.geometry.empty())
        throw std::runtime_error("GenFit requires TRACKING.GenfitGeometry pointing to a TGeo file");
    if (tracking.Has("GenfitCovariance")) p.genfit.covariance=tracking.Get("GenfitCovariance").text;
    if (tracking.Has("GenfitUseTOF")) p.genfit.useTOF=flag("GenfitUseTOF");
    if (tracking.Has("GenfitIons")) p.genfit.ions=flag("GenfitIons");
    if (tracking.Has("GenfitAbsPdg")) p.genfit.absPdg=tracking.Get("GenfitAbsPdg");
    if (tracking.Has("GenfitRetryScale")) p.genfit.retryScale=number("TRACKING","GenfitRetryScale");
    if (!(p.genfit.retryScale>=1.) || !std::isfinite(p.genfit.retryScale))
        throw std::runtime_error("GenfitRetryScale must be finite and at least 1");
    if (p.genfit.covariance!="cluster" && p.genfit.covariance!="adaptive" && p.genfit.covariance!="constant")
        throw std::runtime_error("GenfitCovariance must be cluster, adaptive or constant");
    if (p.genfit.absPdg) {
        try { TPCParticleID::Lookup(p.genfit.absPdg); }
        catch (const std::invalid_argument& e) { throw std::runtime_error(std::string("GenfitAbsPdg: ")+e.what()); }
    }
    if (files.Section("DISPLAY").Has("EventDisplayBufferCount"))
        p.eventDisplayBufferCount = get("DISPLAY","EventDisplayBufferCount");
    if (p.eventDisplayBufferCount<1) throw std::runtime_error("EventDisplayBufferCount must be positive");
    p.entry = get("DISPLAY","Entry");
    p.track = get("DISPLAY","Track");
    p.cluster = get("DISPLAY","Cluster");
    p.condition = get("DISPLAY","Condition").text;
    p.x = get("DISPLAY","X");
    p.y = get("DISPLAY","Y");
    p.z = get("DISPLAY","Z");
    if (const auto* visual=files.FindSection("VISUAL"))
        p.palette=PaletteId(visual->Get("Palette"));
    p.policy = get("PERFORMANCE","Policy").text;
    if (files.Section("PERFORMANCE").Has("TOFSigmaPs"))
        p.tofSigmaPs=number("PERFORMANCE","TOFSigmaPs",true);
    p.genfit.tofSigmaPs=p.tofSigmaPs;
    if (files.Section("PERFORMANCE").Has("Mode"))
        p.performanceMode=get("PERFORMANCE","Mode").text;
    if (p.performanceMode!="elementary" && p.performanceMode!="ion")
        throw std::runtime_error("PERFORMANCE.Mode must be elementary or ion");
    p.stride = get("PERFORMANCE","Stride");
    p.maxEvents = get("PERFORMANCE","MaxEvents");
    p.diffusionT = number("PERFORMANCE","DiffusionT",true);
    p.diffusionL = number("PERFORMANCE","DiffusionL",true);
    p.xi.maxDca = number("XI","MaxDca");
    p.xi.lambdaWindow = number("XI","LambdaWindow");
    p.xi.xiWindow = number("XI","XiWindow");
    p.xi.pidAmbiguity = number("XI","PidAmbiguity",true);
    p.xi.pidScale = get("XI","PidScale").text=="tracking" ? p.fit.dEdxScale : number("XI","PidScale");
    p.xi.baryonSearch = number("XI","BaryonSearch",true);

    if (p.bz==0) throw std::runtime_error("FIELD.Bz must be nonzero");
    if (p.workers<1) throw std::runtime_error("TRACKING.Workers must be positive");
    if (p.method!="hybrid" && p.method!="following" && p.method!="hough")
        throw std::runtime_error("TRACKING.Method must be hybrid, following or hough");
    if (p.source!="auto" && p.source!="smeared" && p.source!="unsmeared")
        throw std::runtime_error("TRACKING.Source must be auto, smeared or unsmeared");
    if (p.entry<0 || p.track<0 || p.cluster < -1) throw std::runtime_error("Invalid DISPLAY indices");
    if (p.policy!="cluster" && p.policy!="electron")
        throw std::runtime_error("PERFORMANCE.Policy must be cluster or electron");
    if (p.stride<1 || p.maxEvents<0) throw std::runtime_error("Invalid PERFORMANCE.Stride or MaxEvents");

    gParamManager = std::move(files);
    *this = std::move(p);
}
}
