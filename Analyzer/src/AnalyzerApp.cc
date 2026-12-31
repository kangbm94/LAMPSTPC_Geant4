#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "AnalyzerOutput.hh"
#include "AnalyzerPlotStyle.hh"
#include "TApplication.h"
#include "TCanvas.h"
#include "TROOT.h"
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <vector>

namespace analyzer {
namespace {
namespace fs = std::filesystem;

fs::path Home(const fs::path& executable)
{
    if (executable.has_parent_path()) return fs::canonical(executable).parent_path().parent_path();
    // Also support calling the program by name through PATH.
    const char* path=std::getenv("PATH");
    std::istringstream dirs(path ? path : "");
    for (std::string dir; std::getline(dirs,dir,':'); ) {
        auto file=fs::path(dir)/executable;
        if (fs::is_regular_file(file)) return fs::canonical(file).parent_path().parent_path();
    }
    throw std::runtime_error("Cannot locate Analyzer/bin");
}

bool HasEntry(const std::string& name, Mode mode)
{
    return mode==Mode::Display && name!="PadLookup";
}

bool HasTrack(const std::string& name)
{
    return name=="EventDisplay" || name=="TPCHitSmearingDiagnostics";
}

bool HasCluster(const std::string& name)
{
    return name=="TPCClusterDiagnostics" || name=="EventDisplay";
}

void Help(const std::string& name, Mode mode, int first, int last)
{
    std::cout<<"Usage: "<<name;
    if (first) std::cout<<" INPUT.root";
    if (first==2) std::cout<<" SECOND.root";
    if (last>first) std::cout<<" [SECOND.root]";
    std::cout<<" [options]\n"
             <<"  -c, --config FILE        manifest (default Analyzer/param/default.conf)\n"
             <<"  --check-config           validate parameters without running\n"
             <<"  --set SECTION.Key=value  override a setting for this run\n";
    if (mode!=Mode::Figures)
        std::cout<<"  -o, --output NAME        filename under Analyzer/out/"<<name<<"/\n";
    if (HasEntry(name,mode)) std::cout<<"  --entry N                zero-based event entry\n";
    if (name=="TPCHitSmearingDiagnostics") std::cout<<"  --track N                Geant4 track ID (0 selects automatically)\n";
    else if (HasTrack(name)) std::cout<<"  --track N                zero-based track index\n";
    if (HasCluster(name)) std::cout<<"  --cluster N              zero-based cluster index\n";
    if (name=="EventDisplay") std::cout<<"  INPUT.root               Geant4 (on demand) or tracked (saved tracks)\n"
        <<"  SECOND.root              optional Geant4 overlay or pre-refit tracked file\n"
        <<"  --propagate              inspect nearby clusters (--cluster selects a match)\n"
        <<"                           save a snapshot and .txt report, or use -o NAME.txt\n"
        <<"  --refit                  compare before/after cluster refit (--cluster selects focus)\n"
        <<"  --where EXPR             tracked input only: all, ambiguous, disagree or a ROOT cut\n";
    if (name=="TPCPerformance") std::cout<<"  --mode elementary|ion    override PERFORMANCE.Mode\n";
    if (mode==Mode::Display) std::cout<<"  --batch                  save a snapshot without opening a window\n"
        <<"  --interactive            open a window (default without -o)\n";
    if (mode==Mode::Tracking) std::cout<<"  --workers N              override TRACKING.Workers\n";
    std::cout<<"  -h, --help               show this help\n";
}

std::string DefaultName(const std::string& name, Mode mode, const Run& r)
{
    const auto stem=fs::path(r.input).stem().string();
    const auto& p=r.params;
    if (mode==Mode::Tracking) return stem+"_tracked.root";
    if (name=="XiReconstruction") return stem+"_xi.root";
    if (name=="TPCPerformance")
        return stem+"_"+p.policy+(p.performanceMode=="ion" ? "_ion_performance.root" : "_performance.root");
    if (name=="PadLookup") return "pads.png";
    if (name=="EventDisplay" && !p.condition.empty() && p.condition!="all")
        return stem+(r.propagate ? "_selection_propagation.png" : r.refit ? "_selection_refit.png" : "_selection.png");
    auto view=stem+"_e"+std::to_string(p.entry);
    if (HasTrack(name)) view+="_t"+std::to_string(p.track);
    if (HasCluster(name) && p.cluster>=0) view+="_c"+std::to_string(p.cluster);
    if (r.refit) view+="_refit";
    if (r.propagate) view+="_propagation";
    return view+".png";
}
}

int Main(int argc, char** argv, const char* program, Mode mode, int minInputs, int maxInputs,
         Function process)
try {
    const std::string name=program;
    const auto base=Home(argv[0]);
    const auto dir=base/"out"/name;
    fs::path config=base/"param/default.conf", output;
    bool refit=false, propagate=false, check=false, explicitMode=false, interactive=mode==Mode::Display;
    AnalyzerParameterManager::Overrides overrides;
    std::vector<std::string> inputs;
    for (int i=1;i<argc;++i) {
        const std::string arg=argv[i];
        auto next=[&]() -> std::string {
            if (++i>=argc) throw std::runtime_error("Missing value for "+arg);
            return argv[i];
        };
        if (arg=="--help" || arg=="-h") { Help(name,mode,minInputs,maxInputs); return 0; }
        if (arg=="--config" || arg=="-c") config=next();
        else if (arg=="--check-config") check=true;
        else if ((arg=="-o" || arg=="--output") && mode!=Mode::Figures) output=next();
        else if (arg=="--propagate" && name=="EventDisplay") propagate=true;
        else if (arg=="--refit" && name=="EventDisplay") refit=true;
        else if (arg=="--batch" || (arg=="--interactive" && mode==Mode::Display)) {
            interactive=arg=="--interactive";
            explicitMode=true;
        } else if (arg=="--set") {
            const auto setting=next();
            const auto eq=setting.find('=');
            if (eq==std::string::npos || !eq) throw std::runtime_error("Use --set SECTION.Key=value");
            overrides[setting.substr(0,eq)]=setting.substr(eq+1);
        } else if (arg=="--where" && name=="EventDisplay") overrides["DISPLAY.Condition"]=next();
        else if (arg=="--mode" && name=="TPCPerformance") overrides["PERFORMANCE.Mode"]=next();
        else if (arg=="--workers" && mode==Mode::Tracking) overrides["TRACKING.Workers"]=next();
        else if (arg=="--entry" && HasEntry(name,mode)) overrides["DISPLAY.Entry"]=next();
        else if (arg=="--track" && HasTrack(name)) overrides["DISPLAY.Track"]=next();
        else if (arg=="--cluster" && HasCluster(name)) overrides["DISPLAY.Cluster"]=next();
        else if (!arg.empty() && arg[0]=='-') throw std::runtime_error("Unknown option "+arg);
        else inputs.push_back(arg);
    }
    if (refit && propagate) throw std::runtime_error("Select one initial view with --refit or --propagate");
    if (!check && (int(inputs.size())<minInputs || int(inputs.size())>maxInputs)) {
        Help(name,mode,minInputs,maxInputs);
        return 2;
    }
    if (config.empty()) throw std::runtime_error("Empty configuration filename");
    AnalyzerParameterManager params{};
    params.Load(config,overrides);
    std::cout<<"Loaded "<<config<<"  method="<<params.method<<"  workers="<<params.workers
             <<"  secondary="<<params.secondary<<"  propagationSearch="<<params.recover
             <<"  removal="<<params.removal.enabled<<"  maxPull="<<params.removal.maxPull
             <<"  Bz="<<params.bz<<" T";
    if (mode==Mode::Tracking) std::cout<<"  energyLoss="<<params.energyLoss;
    if (name=="EventDisplay") std::cout<<"  EventDisplayBufferCount="<<params.eventDisplayBufferCount;
    if (name=="TPCPerformance") std::cout<<"  mode="<<params.performanceMode;
    std::cout<<'\n';
    if (mode==Mode::Tracking && params.energyLoss=="genfit") {
#ifdef LAMPS_HAS_GENFIT
        if (!fs::is_regular_file(params.genfit.geometry))
            throw std::runtime_error("Missing GenFit geometry: "+params.genfit.geometry+
                ". Export it with LAMPSMC --export-geometry or select --set TRACKING.EnergyLossCorrection=kalman or off");
        std::cout<<"GenFit geometry="<<params.genfit.geometry<<"  covariance="<<params.genfit.covariance
                 <<"  PID="<<(params.genfit.absPdg ? std::to_string(params.genfit.absPdg) :
                              params.genfit.ions ? "dE/dx (pions, protons, ions)" : "dE/dx (pions, protons)")
                 <<(params.genfit.useTOF && !params.genfit.absPdg ? " + TOF when matched" : "")
                 <<"  reference=beamAxis  retryScale="<<params.genfit.retryScale<<'\n';
#else
        throw std::runtime_error("Rebuild Analyzer with -DLAMPS_WITH_GENFIT=ON");
#endif
    }
    if (check) return 0;

    for (auto& file:inputs) {
        if (file.find("://")!=std::string::npos) continue;
        if (!fs::is_regular_file(file)) throw std::runtime_error("Missing input "+file);
        file=fs::canonical(file).string();
    }
    inputs.resize(2);
    if (mode==Mode::Display && !explicitMode && !output.empty()) interactive=false;
    std::unique_ptr<TApplication> app;
    Run run{params,inputs[0],inputs[1],{},interactive,
            refit || (!propagate && name=="EventDisplay" && params.cluster>=0),propagate};
    if (output.empty() && mode!=Mode::Figures && !(interactive && mode==Mode::Display))
        output=DefaultName(name,mode,run);
    if (!output.empty()) {
        if (output.has_parent_path() || output=="." || output=="..")
            throw std::runtime_error("Supply a filename for -o. Output directory is "+dir.string());
        const auto ext=output.extension();
        if ((mode==Mode::RootFile || mode==Mode::Tracking) && ext!=".root")
            throw std::runtime_error("Expected a .root output name");
        if (mode==Mode::Display && ext!=".png" && ext!=".pdf" && ext!=".svg" && !(propagate && ext==".txt"))
            throw std::runtime_error("Choose a .png, .pdf or .svg snapshot");
        run.output=(dir/output).string();
    }
    fs::create_directories(dir);
    figures=dir/"figs";
    colorPalette=params.palette;
    std::cout<<"Output directory "<<dir<<std::endl;

    int count=1;
    char* arguments[]={argv[0],nullptr};
    if (interactive) {
        app=std::make_unique<TApplication>(program,&count,arguments);
        if (gROOT->IsBatch()) throw std::runtime_error("No graphical display available. Use --batch");
    } else gROOT->SetBatch(true);
    process(run);
    if (!run.output.empty()) {
        if (!fs::is_regular_file(run.output) || !fs::file_size(run.output))
            throw std::runtime_error("Could not save "+run.output);
        std::cout<<"Output "<<run.output<<std::endl;
    }
    if (interactive) {
        auto* window=dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->First());
        if (!window) throw std::runtime_error("No display window was created");
        window->Connect("Closed()","TApplication",app.get(),"Terminate()");
        app->Run(true);
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<program<<": "<<e.what()<<std::endl;
    return 1;
}
}
