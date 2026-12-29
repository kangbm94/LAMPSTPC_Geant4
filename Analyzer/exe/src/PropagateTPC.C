/// @file
/// @brief Extrapolate a fitted helix from a tracked event and report nearby clusters.
/// Print predicted positions, residuals and scores without modifying track assignments.

// From build/: root -l -b -q 'Analyzer/exe/src/PropagateTPC.C("Out/mixed_secondary.root",3801,14,true)'
#ifdef ANALYZER_COMPILED
#include "../../include/TPCHitPropagator.hh"
#else
#include "../../src/TPCHitPropagator.cc"
#endif
#include "TDirectory.h"
#include "TFile.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <cstdio>
#include <memory>
#include <iostream>

namespace tpc_propagation {
std::string Inspect(const char* name, Long64_t entry, int index, bool includeAssigned,
                    const TPCHitPropagator& propagator, const char* output="")
{
    TDirectory::TContext context;
    TFile file(name,"READ");
    auto* tree=file.Get<TTree>("tree");
    if (!tree || !file.Get("tracking")) return "Expected TrackTPC output";
    for (auto key:{"eventID","trackFitted","helix_sense","clusterLayer","clusterTrack",
                  "clusterX","clusterY","clusterZ","helix_cx","helix_cy","helix_r",
                  "helix_phi0","helix_dz","helix_z0","trackLength"})
        if (!tree->GetBranch(key)) return std::string("Missing branch ")+key;
    if (entry<0 || entry>=tree->GetEntries()) return "Entry outside the tracked file";
    if (index<0 || !(propagator.extension>=0.) || !(propagator.xyTolerance>0.) ||
        !(propagator.zTolerance>0.) || !std::isfinite(propagator.extension+
            propagator.xyTolerance+propagator.zTolerance)) return "Invalid track index or propagation limits";
    TTreeReader r(tree);
    using Ints=TTreeReaderValue<std::vector<int>>;
    using Reals=TTreeReaderValue<std::vector<double>>;
    TTreeReaderValue<int> event(r,"eventID");
    Ints fitted(r,"trackFitted"), sense(r,"helix_sense"), layer(r,"clusterLayer"), assigned(r,"clusterTrack");
    Reals x(r,"clusterX"),y(r,"clusterY"),z(r,"clusterZ"),cx(r,"helix_cx"),cy(r,"helix_cy"),
          radius(r,"helix_r"),phi(r,"helix_phi0"),pitch(r,"helix_dz"),z0(r,"helix_z0"),length(r,"trackLength");
    if (r.SetEntry(entry)!=TTreeReader::kEntryValid) return "Cannot read track and cluster branches";
    if (size_t(index)>=fitted->size() || !fitted->at(index)) return "Choose a fitted track in this event";
    for (auto* v:{&cx,&cy,&radius,&phi,&pitch,&z0,&length})
        if ((**v).size()!=fitted->size()) return "Inconsistent helix vectors";
    if (sense->size()!=fitted->size() || assigned->size()!=layer->size() ||
        x->size()!=layer->size() || y->size()!=layer->size() || z->size()!=layer->size())
        return "Inconsistent track or cluster vectors";

    TPCHelixTrack t;
    t.fitted=true;
    t.sense=sense->at(index);
    t.helix_cx=cx->at(index); t.helix_cy=cy->at(index); t.helix_r=radius->at(index);
    t.phi0=phi->at(index); t.helix_dz=pitch->at(index); t.helix_z0=z0->at(index);
    t.length=length->at(index);
    std::vector<TPCHitCluster> clusters(layer->size());
    for (size_t i=0;i<clusters.size();++i) {
        auto& c=clusters[i];
        c.layer=layer->at(i);
        c.x=x->at(i); c.y=y->at(i); c.z=z->at(i);
    }
    const auto hits=propagator.Find(t,index,clusters,*assigned,includeAssigned);
    std::unique_ptr<FILE,decltype(&std::fclose)> report(nullptr,&std::fclose);
    if (*output) {
        report.reset(std::fopen(output,"w"));
        if (!report) return "Cannot write propagation report";
    }
    auto print = [&](const char* format, auto... args) {
        std::printf(format,args...);
        if (report) std::fprintf(report.get(),format,args...);
    };
    print("Event %d / track %d, fitted path 0 to %.2f mm, extension %.1f mm per end\n",
           *event,index,t.length,propagator.extension);
    print("%s"," cluster layer track    path      predX    predY    predZ     dXY      dZ   score\n");
    int freeCount=0;
    for (const auto& hit:hits) {
        const auto& p=hit.prediction.position;
        print("%8d%6d%6d%9.2f  %8.2f %8.2f %8.2f %7.2f %7.2f %7.3f\n",
               hit.cluster,clusters[hit.cluster].layer,hit.assignedTrack,hit.prediction.path,
               p.X(),p.Y(),p.Z(),hit.residualXY,hit.residualZ,hit.score);
        freeCount+=hit.assignedTrack<0;
    }
    print("%d free clusters (track -1), %zu on other tracks. All distances in mm.\n",
           freeCount,hits.size()-freeCount);
    return {};
}
}

void PropagateTPC(const char* tracked, Long64_t entry, int track, bool includeAssigned=false,
                  double extension=TPCHitPropagator{}.extension,
                  double xyTolerance=TPCHitPropagator{}.xyTolerance,
                  double zTolerance=TPCHitPropagator{}.zTolerance)
{
    const auto error=tpc_propagation::Inspect(tracked,entry,track,includeAssigned,
                                             {extension,xyTolerance,zTolerance});
    if (!error.empty()) {
        std::cerr<<"PropagateTPC: "<<error<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
