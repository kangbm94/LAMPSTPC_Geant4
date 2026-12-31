#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "TColor.h"
#include "TInterpreter.h"
#include "TROOT.h"
#include <iostream>

int main(int argc, char** argv)
try {
    if (argc!=2) return 1;
    gROOT->SetBatch(true);
    analyzer::AnalyzerParameterManager p{};
    namespace fs=std::filesystem;
    p.Load(argv[1]);
    if (p.palette!=0 || p.eventDisplayBufferCount!=100) return 15;
    p.Load(argv[1],{{"VISUAL.Palette","kRainbow"},{"DISPLAY.EventDisplayBufferCount","3"}});
    if (p.palette!=kRainBow || p.eventDisplayBufferCount!=3) return 16;
    p.Load(argv[1],{{"VISUAL.Palette","57"}});
    if (p.palette!=kBird) return 17;
    const auto bundled=fs::absolute(fs::path(argv[1]).parent_path()/
                                   "../../param/Geometry/LAMPSGeometry.root").lexically_normal();
    for (const std::string mode : {"genfit","kalman","off"}) {
        p.Load(argv[1],{{"TRACKING.EnergyLossCorrection",mode}});
        if (p.energyLoss!=mode || p.genfit.geometry!=bundled.string() ||
            p.fit.dEdxScale!=.58 || p.xi.pidScale!=p.fit.dEdxScale) return 7;
        if (p.genfit.absPdg!=0 || p.genfit.retryScale!=1.5) return 10;
    }
    p.Load(argv[1],{{"TRACKING.GenfitAbsPdg","2212"},{"TRACKING.GenfitRetryScale","1"}});
    if (p.genfit.absPdg!=2212 || p.genfit.retryScale!=1.) return 11;
    p.Load(argv[1],{{"TRACKING.GenfitAbsPdg","1000020040"},{"TRACKING.GenfitIons","false"}});
    if (p.genfit.absPdg!=1000020040 || p.genfit.ions) return 14;
    try {
        p.Load(argv[1],{{"TRACKING.GenfitAbsPdg","321"}});
        return 12;
    } catch (const std::runtime_error&) {}
    p.Load(argv[1],{{"TRACKING.EnergyLossCorrection","off"},{"TRACKING.GenfitGeometry","custom.root"}});
    if (p.genfit.geometry!=fs::absolute("custom.root").string()) return 9;
    if (!p.removal.enabled || p.recover || p.removal.maxPull!=4. || p.performanceMode!="elementary" || p.tofSigmaPs!=300. || !p.genfit.useTOF || p.genfit.tofSigmaPs!=300.) return 8;
    p.Load(argv[1],{{"TRACKING.Workers","3"},{"TRACKING.EnergyLossCorrection","true"},
                    {"TRACKING.DEdxScale","0.73"},
                    {"TRACKING.BadClusterRemoval","false"},{"TRACKING.MaxClusterPull","5.5"},
                    {"FIELD.Bz","-0.8"},{"DISPLAY.Condition","patternflag==2"},{"PERFORMANCE.Mode","ion"},{"PERFORMANCE.TOFSigmaPs","0"},{"TRACKING.GenfitUseTOF","false"}});
    const auto& tracking=gParamManager.Section("TRACKING");
    if (p.workers!=3 || tracking.Get<int>("Workers")!=3 || p.removal.enabled || p.removal.maxPull!=5.5 ||
        p.energyLoss!="kalman" || !tracking.Get<bool>("EnergyLossCorrection") ||
        p.bz!=-0.8 || gParamManager.FIELD.Get<double>("Bz")!=p.bz ||
        p.condition!="patternflag==2" || p.performanceMode!="ion" || p.tofSigmaPs!=0. || p.genfit.tofSigmaPs!=0. || p.genfit.useTOF ||
        p.fit.dEdxScale!=.73 || p.xi.pidScale!=.73 ||
        TPCFitOptions::FromMetadata(p.fit.Metadata()).dEdxScale!=.73) return 2;

    // Failed reloads must preserve both the run settings and shared lookup.
    for (const auto& key:{"DISPLAY.EventDisplayBufferCount","VISUAL.Palette","PERFORMANCE.Mode","PERFORMANCE.TOFSigmaPs","TRACKING.Workers","TRACKING.Unknown","TRACKING.EnergyLossCorrection","TRACKING.SecondarySearch",
                         "TRACKING.BadClusterRemoval","TRACKING.MaxClusterPull","TRACKING.GenfitRetryScale","TRACKING.DEdxScale"}) {
        try {
            p.Load(argv[1],{{key,"-1"}});
            return 3;
        } catch (const std::runtime_error&) {}
        if (p.workers!=3 || gParamManager.Section("TRACKING").Get<int>("Workers")!=3) return 4;
    }

    // Exercise ROOT's string-to-symbol lookup on the linked native callbacks.
    // No canvas is open, so these click handlers return without drawing.
    analyzer::RegisterCallbacks();
    for (const char* call:{"tpc_view::Propagate();","tpc_view::Refit();","pad_view::Diffusion();","tpc_view::Click();","xi_view::Click();","pad_view::Click();",
                           "lamps_display::View(-1);"}) {
        TInterpreter::EErrorCode error=TInterpreter::kNoError;
        gInterpreter->ProcessLine(call,&error);
        if (error!=TInterpreter::kNoError) return 5;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 6;
}
