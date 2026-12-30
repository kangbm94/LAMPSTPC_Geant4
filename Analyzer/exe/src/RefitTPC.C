/// @file
/// @brief Refit tracks from a file produced with cluster recovery disabled.
/// Apply outlier removal before optional cluster assignment and write a new ROOT file.

// Use a fresh ROOT session. For GenFit input, run the compiled RefitTPC command.
#ifdef ANALYZER_COMPILED
#include "../../include/TPCTruthIO.hh"
#include "TFile.h"
#include "TNamed.h"
#include "TROOT.h"
#include "TSystem.h"
#include <iostream>
#include <iomanip>
#include <filesystem>
#else
#include "../../include/LoadAnalyzer.hh"
#endif

#include "../../include/TPCKalmanReader.hh"
#ifdef LAMPS_HAS_GENFIT
#include "GenfitManager.hh"
#endif

namespace tpc_refit {
struct Reader {
    using I=TTreeReaderValue<tpc_io::Ints>;
    using D=TTreeReaderValue<tpc_io::Reals>;
    TTreeReader& r;
    I layer{r,"clusterLayer"},mask{r,"clusterSectorMask"},membership{r,"hitCluster"};
    D x{r,"clusterX"},y{r,"clusterY"},z{r,"clusterZ"},energy{r,"clusterEdep"},
      sx{r,"clusterSigmaX"},sy{r,"clusterSigmaY"},sz{r,"clusterSigmaZ"},cov{r,"clusterCovXY"};
    I counts{r,"trackNClusters"},indices{r,"trackClusterIndices"},flag{r,"patternflag"},
      sense{r,"helix_sense"},fitted{r,"trackFitted"},ndf{r,"trackNdf"};
    TTreeReaderValue<std::vector<std::string>> method{r,"trackMethod"};
    D cx{r,"helix_cx"},cy{r,"helix_cy"},radius{r,"helix_r"},phi{r,"helix_phi0"},
      z0{r,"helix_z0"},pitch{r,"helix_dz"},length{r,"trackLength"},
      edep{r,"trackEdep"},rms{r,"trackSeedRms"},seed{r,"trackSeedChi2"},chi2{r,"trackChi2"};

    std::unique_ptr<I> iterations,converged;

    void Restore(TPCEvent& event) {
        event.clusters.resize(layer->size());
        for (size_t j=0;j<layer->size();++j) {
            event.clusters[j]={layer->at(j),mask->at(j),x->at(j),y->at(j),z->at(j),
                               energy->at(j),sx->at(j),sy->at(j),sz->at(j),cov->at(j),{}};
        }
        for (size_t j=0;j<event.hits.size();++j)
            event.clusters.at(membership->at(j)).hitIndices.push_back(j);
        event.tracks.resize(counts->size());
        size_t offset=0;
        for (size_t i=0;i<counts->size();++i) {
            auto& t=event.tracks[i];
            for (int j=0;j<counts->at(i);++j) t.clusterIndices.push_back(indices->at(offset++));
            t.method=method->at(i); t.patternflag=flag->at(i); t.fitted=fitted->at(i);
            t.fitIterations=iterations ? (**iterations).at(i) : int(t.fitted);
            t.fitConverged=converged ? (**converged).at(i) : t.fitted;
            t.helix_cx=cx->at(i); t.helix_cy=cy->at(i); t.helix_r=radius->at(i);
            t.phi0=phi->at(i); t.sense=sense->at(i); t.helix_z0=z0->at(i); t.helix_dz=pitch->at(i);
            t.edep=edep->at(i); t.length=length->at(i);
            // Recompute even when the recovery pass leaves this track untouched.
            t.dEdx=t.TruncatedDEdx(event.clusters);
            t.seedRms=rms->at(i); t.seedChi2=seed->at(i); t.chi2=chi2->at(i); t.ndf=ndf->at(i);
        }
    }
};

std::string Run(const std::string& input,const std::string& output,TPCClusterRefit pass,
                const GenfitSettings& genfit={}, double dEdxScale=tpc_p20::defaultDEdxScale)
{
    TDirectory::TContext context;
    TFile source(input.c_str(),"READ");
    auto* data=source.Get<TTree>("tree");
    auto* config=source.Get<TNamed>("tracking");
    if (!data || !config || !data->GetBranch("patternflag") || !data->GetBranch("trackLength"))
        return "Expected a TrackTPC file with pattern flags";
    if (source.Get("refit")) return "Input is already refitted";
    if (!pass.removal.enabled && !pass.assign) return "Enable cluster removal or propagation search";
    if (std::filesystem::exists(output)) return "Output exists: "+output;
    const auto& p=pass.propagation;
    if (!(p.extension>=0.) || !(p.xyTolerance>0.) || !(p.zTolerance>0.) ||
        !std::isfinite(p.extension+p.xyTolerance+p.zTolerance)) return "Invalid propagation limits";
    pass.fit=TPCFitOptions::FromMetadata(config->GetTitle());
    pass.fit.dEdxScale=dEdxScale;
    std::istringstream metadata(config->GetTitle());
    std::ostringstream settings;
    const bool usesGenfit=TPCKalmanReader::UsesGenfit(&source);
    for (std::string token; metadata>>token;) {
        const auto key=token.substr(0,token.find('='));
        if (key=="minClusters") pass.minClusters=std::stoi(token.substr(token.find('=')+1));
        if (usesGenfit && (key=="genfitIons" || key=="genfitAbsPdg" || key=="genfitRetryScale" || key=="genfitReference" ||
                           key=="pidCalibration" || key=="genfitUseTOF" || key=="tofSigmaPs"))
            continue;
        if (key!="propagationSearch" && key!="badClusterRemoval" && key!="maxClusterPull" && key!="dEdx" && key!="dEdxScale")
            settings<<token<<' ';
    }
    if (usesGenfit)
        settings<<std::setprecision(17)<<"genfitAbsPdg="<<genfit.absPdg<<" genfitReference=beamAxis "
                <<"genfitIons="<<genfit.ions<<" genfitRetryScale="<<genfit.retryScale<<genfit.PIDMetadata()<<' ';
    settings<<TPCHelixTrack::dEdxMetadata<<" dEdxScale="<<std::setprecision(17)<<dEdxScale<<' '<<pass.Metadata();
    const auto energyLoss=TPCKalmanFilter::FromMetadata(config->GetTitle());
    // Retain the input field, covariance and correction mode. Use current PID and retry settings.
#ifdef LAMPS_HAS_GENFIT
    std::unique_ptr<GenfitManager> genfitManager;
    if (usesGenfit) {
        if (genfit.geometry.empty()) return "GenFit refit requires TRACKING.GenfitGeometry";
        double bz=0.;
        std::string covariance;
        std::istringstream settings(config->GetTitle());
        for (std::string item; settings>>item;) {
            const auto eq=item.find('=');
            const auto key=item.substr(0,eq), value=item.substr(eq+1);
            if (key=="genfitCovariance") covariance=value;
            if (key=="genfitBz") bz=std::stod(value);
        }
        genfitManager=std::make_unique<GenfitManager>();
        genfitManager->Initialize(genfit.geometry,bz,covariance,pass.fit,genfit.absPdg,genfit.retryScale,genfit.ions,
                                  genfit.useTOF,genfit.tofSigmaPs);
    }
#else
    if (usesGenfit) return "Use RefitTPC compiled with LAMPS_WITH_GENFIT=ON";
#endif
    tpc_io::PadReader pads(data,"hit");
    Reader reader{pads.reader};
    if (data->GetBranch("trackFitIterations"))
        reader.iterations=std::make_unique<Reader::I>(pads.reader,"trackFitIterations");
    if (data->GetBranch("trackFitConverged"))
        reader.converged=std::make_unique<Reader::I>(pads.reader,"trackFitConverged");
    TFile dest(output.c_str(),"CREATE");
    if (dest.IsZombie()) return "Cannot create "+output;
    tpc_io::TrackedEvent row;
    TTree tree("tree","LAMPS TPC tracking after propagation and refit");
    row.Bind(tree);
#ifdef LAMPS_HAS_GENFIT
    tpc_performance::TOFMatcher::HitReader tof(pads.reader,*data);
    if (genfitManager) genfitManager->Bind(tree);
#endif
    tpc_io::TruthWriter truth(*data,pads,tree);
    TPCClusterRefit::Stats sum;
    for (Long64_t i=0;i<data->GetEntries();++i) {
        auto event=pads.Read(i);
        reader.Restore(event);
        auto stats=pass.Run(event.clusters,event.tracks);
        sum.removed+=stats.removed; sum.removalFailed+=stats.removalFailed;
        sum.proposals+=stats.proposals; sum.contested+=stats.contested;
        sum.attempts+=stats.attempts; sum.failed+=stats.failed; sum.added+=stats.added;
        event.Associate();
        if (energyLoss.enabled) energyLoss.Run(event.clusters,event.tracks,pass.fit);
#ifdef LAMPS_HAS_GENFIT
        if (genfitManager) {
            if (genfit.useTOF && !genfit.absPdg) event.tofHits=tof.Read();
            genfitManager->Process(event);
        }
#endif
        row.Set(event,pass.fit);
        truth.Set(event);
        if (tree.Fill()<0) return "Cannot write event";
        if ((i+1)%1000==0) std::cout<<i+1<<" events, "<<sum.removed<<" removed, "<<sum.added<<" added clusters"<<std::endl;
    }
    dest.cd();
#ifdef LAMPS_HAS_GENFIT
    if (genfitManager && TNamed("genfitGeometry",genfit.geometry.c_str()).Write()<=0)
        return "Cannot write GenFit geometry reference";
#endif
    if (auto* origin=source.Get<TNamed>("input")) origin->Write();
    if (tree.Write()<=0 || TNamed("tracking",settings.str().c_str()).Write()<=0 ||
        TNamed("refit",pass.Description().c_str()).Write()<=0 ||
        TNamed("beforeRefit",input.c_str()).Write()<=0 || dest.TestBit(TFile::kWriteError))
        return "Failed to write refit output";
    std::cout<<sum.removed<<" removed clusters, "<<sum.removalFailed<<" removal rollbacks, "
             <<sum.proposals<<" proposals, "<<sum.contested<<" contested clusters, "
             <<sum.attempts<<" attempted fits, "<<sum.failed<<" rolled back, "<<sum.added<<" added clusters\n";
    return {};
}
}

void RefitTPC(const char* input,const char* output,double extension=400.,double xyTolerance=7.,double zTolerance=12.,
              bool badClusterRemoval=true,double maxClusterPull=4.,bool assign=false)
{
    const auto error=tpc_refit::Run(input,output,{{extension,xyTolerance,zTolerance},{},{badClusterRemoval,maxClusterPull},assign});
    if (!error.empty()) {
        std::cerr<<"RefitTPC: "<<error<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
