/// @file
/// @brief Connect tracking and display commands to their ROOT views and interactive callbacks.

#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "src/DisplayTPC.C"
#include "src/DisplayClusters.C"
#include "src/DisplayRefitTPC.C"
#include "src/DisplayXi.C"
#include "src/LAMPSTPCDisplay.C"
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
            void Global(); void Charge(); void Drift(); void Neighbor(); void Overlay(); void Browse(int); void Sort();
        }
        namespace tpc_view {
            void Move(int,int); void Click(); void Inspect(); void Toggle(int); void ToggleFilter();
        }
        namespace xi_view { void Action(int); void Click(); }
    )")) throw std::runtime_error("Failed to register ROOT display callbacks");
}

/// Reconstruct a Geant4 file in batch mode or preview an event before writing tracks.
void TPCTrack(const Run& r)
{
    const auto& p=r.params;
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
    if (!r.interactive) {
        manager.Run(r.input,r.output,p.source);
        return;
    }

    RegisterCallbacks();
    manager.InitializeGenfit();
    if (!tpc_view::Preview(r.input,manager,p.source))
        throw std::runtime_error("Cannot preview the input");
    if (std::filesystem::exists(r.output)) {
        std::cout<<"Preview only, keeping "<<r.output<<std::endl;
        return;
    }
    manager.Run(r.input,r.output,p.source,[] {
        TDirectory::TContext context;
        gSystem->ProcessEvents();
    });
    tpc_view::UseStored(r.output);
}

void EventDisplay(const Run& r)
{
    if (r.interactive) RegisterCallbacks();
    const auto& p=r.params;
    DisplayTPC(r.input.c_str(),p.entry,p.track,r.output.c_str(),r.second.c_str(),p.condition);
}

void ClusterDisplay(const Run& r)
{
    if (r.interactive) RegisterCallbacks();
    const auto& p=r.params;
    DisplayClusters(r.input.c_str(),p.entry,p.cluster,p.clustering.maxZSpan,
                    p.clustering.crossSectors,p.source.c_str(),r.output.c_str());
}

void HitDisplay(const Run& r)
{
    if (r.interactive) RegisterCallbacks();
    lamps_display::clustering=r.params.clustering;
    LAMPSTPCDisplay(r.input.c_str(),r.params.entry,r.params.track,r.output.c_str());
}

void DisplayXi(const Run& r)
{
    if (r.interactive) RegisterCallbacks();
    ::DisplayXi(r.input.c_str(),r.params.entry,r.output.c_str(),r.second.c_str());
}

void DisplayRefitTPC(const Run& r)
{
    ::DisplayRefitTPC(r.input.c_str(),r.params.entry,r.params.track,r.output.c_str(),
                      r.second.c_str(),r.params.cluster);
}
}
