/// @file
/// @brief Connect tracking and display commands to their ROOT views and interactive callbacks.

#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "src/DisplayTPC.C"
#include "src/TPCClusterDiagnostics.C"
#include "src/XiEventDisplay.C"
#include "src/TPCHitSmearingDiagnostics.C"
#include "TInterpreter.h"

namespace analyzer {
// TButton and TPad::AddExec resolve callback names through ROOT. Publish
// just the declarations. All implementations are linked into the program.
void RegisterCallbacks()
{
    if (!gInterpreter->Declare(R"(
        namespace lamps_display { void View(int); void Move(int); void MoveTrack(int); }
        namespace pad_view {
            void Move(int,int); void Click(); void MoveTrack(int); void Inspect();
            void Adjust(double); void ToggleSectors(); void ToggleRange(); void Page(int);
            void Global(); void Charge(); void Drift(); void Diffusion(); void Neighbor(); void Overlay(); void Browse(int); void Sort();
        }
        namespace tpc_view {
            void Move(int,int); void Click(); void Inspect(); void Toggle(int); void ToggleFilter(); void Refit(); void Propagate();
        }
        namespace xi_view { void Action(int); void Click(); }
    )")) throw std::runtime_error("Failed to register ROOT display callbacks");
}

static TPCAnalysisManager Tracker(const AnalyzerParameterManager& p)
{
    TPCAnalysisManager manager(p.method);
    manager.workers=p.workers;
    manager.clustering=p.clustering;
    manager.secondarySearch.enabled=p.secondary;
    static_cast<TPCFitOptions&>(manager.fit)=p.fit;
    manager.finalization.propagationSearch=p.recover;
    manager.finalization.removal=p.removal;
    manager.finalization.propagation=p.propagation;
    manager.energyLoss.enabled=p.energyLoss=="kalman";
    manager.energyLoss.bz=p.bz;
    manager.energyLoss.massGeV=p.mass;
    if (p.energyLoss=="genfit") manager.genfit=p.genfit;
    return manager;
}

void TPCTracking(const Run& r)
{
    Tracker(r.params).Run(r.input,r.output,r.params.source);
}

static bool IsTracked(const std::string& path)
{
    TDirectory::TContext context;
    TFile file(path.c_str(),"READ");
    auto* tree=file.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Expected an event tree in "+path);
    return tree->GetBranch("helix_cx");
}

void EventDisplay(const Run& r)
{
    if (r.interactive) RegisterCallbacks();
    const auto& p=r.params;
    auto manager=Tracker(p);
    tpc_view::trialRefit=manager.finalization;
    tpc_view::includeAssigned=p.includeAssigned;
    if (IsTracked(r.input)) {
        const bool paired=!r.second.empty() && IsTracked(r.second);
        tpc_view::originalFile=paired ? r.second : "";
        DisplayTPC(r.input.c_str(),p.entry,p.track,"",paired ? "" : r.second.c_str(),p.condition);
    } else {
        if (!r.second.empty() || (!p.condition.empty() && p.condition!="all"))
            throw std::runtime_error("A second input and --where require a tracked first file");
        manager.InitializeGenfit();
        // Release the cached manager before ROOT destroys its geometry.
        r.onClose=[] { tpc_view::view.load={}; };
        tpc_view::Preview(r.input,manager,p.source,p.entry,p.track,p.eventDisplayBufferCount);
    }
    if (r.propagate) {
        tpc_view::InspectPropagation(p.cluster,r.output);
        return;
    }
    auto* canvas=r.refit ? tpc_view::CompareRefit(p.cluster) : tpc_view::Canvas();
    if (!canvas) throw std::runtime_error("Could not open event display");
    if (!r.output.empty()) canvas->SaveAs(r.output.c_str());
}

void TPCClusterDiagnostics(const Run& r)
{
    if (r.interactive) RegisterCallbacks();
    const auto& p=r.params;
    ::TPCClusterDiagnostics(r.input.c_str(),p.entry,p.cluster,p.clustering.maxZSpan,
                    p.clustering.crossSectors,p.source.c_str(),r.output.c_str());
}

void TPCHitSmearingDiagnostics(const Run& r)
{
    if (r.interactive) RegisterCallbacks();
    lamps_display::clustering=r.params.clustering;
    ::TPCHitSmearingDiagnostics(r.input.c_str(),r.params.entry,r.params.track,r.output.c_str());
}

void XiEventDisplay(const Run& r)
{
    if (r.interactive) RegisterCallbacks();
    ::XiEventDisplay(r.input.c_str(),r.params.entry,r.output.c_str(),r.second.c_str());
}

}
