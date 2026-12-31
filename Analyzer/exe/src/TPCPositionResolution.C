/// @file
/// @brief Estimate transverse and Z cluster resolution with and without each sampled cluster in the fit.
/// Save residuals, tables and plots for a tracked file and an optional paired refit.

#include "../../include/AnalyzerOutput.hh"
#ifdef ANALYZER_COMPILED
#include "../../include/TPCAnalysisManager.hh"
namespace tpc_position { std::string Plot(const std::string& stem); }
#else
#include "../../src/TPCHelixTrack.cc"
#include "../../src/TPCResolution.cc"
#include "../../src/TPCTrackFit.cc"
#include "../../src/TPCPositionPlots.cc"
#endif
#include "../../../include/LAMPSPadGeometry.hh"
#include "TFile.h"
#include "TNamed.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TSystem.h"
#include "TROOT.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

namespace tpc_position {
using Clusters=std::vector<TPCHitCluster>;
using I=TTreeReaderValue<std::vector<int>>;
using D=TTreeReaderValue<std::vector<double>>;

struct Input {
    TTreeReader r;
    TTreeReaderValue<int> event{r,"eventID"};
    I counts{r,"trackNClusters"},indices{r,"trackClusterIndices"},sense{r,"helix_sense"},
      fitted{r,"trackFitted"},flag{r,"patternflag"},assigned{r,"clusterTrack"},
      layer{r,"clusterLayer"},pads{r,"clusterNHits"};
    D x{r,"clusterX"},y{r,"clusterY"},z{r,"clusterZ"},cx{r,"helix_cx"},cy{r,"helix_cy"},
      radius{r,"helix_r"},phi{r,"helix_phi0"},pitch{r,"helix_dz"},z0{r,"helix_z0"};
    explicit Input(TTree* tree):r(tree) {}
    TPCHelixTrack Track(int i,size_t& offset) {
        TPCHelixTrack t;
        t.helix_cx=cx->at(i); t.helix_cy=cy->at(i); t.helix_r=radius->at(i);
        t.helix_z0=z0->at(i); t.helix_dz=pitch->at(i); t.phi0=phi->at(i); t.sense=sense->at(i);
        t.fitted=fitted->at(i); t.patternflag=flag->at(i);
        for (int j=0;j<counts->at(i);++j) t.clusterIndices.push_back(indices->at(offset++));
        return t;
    }
};

struct Residual { double xy,z; };
struct Measurement { Residual in,out; };

struct Geometry {
    double incidence,dip,spanPhi,spanZ;
};

// The layer normal is radial at the projected point. Fold inward and
// outward crossings together. Spans are local tangent approximations.
Geometry LocalGeometry(const TPCHelixTrack& t,const TPCHitCluster& c)
{
    const double angle=t.Incidence(c);
    const double radial=std::cos(angle);
    const double degrees=180./std::acos(-1.);
    const double slope=std::abs(std::tan(t.helix_dz));
    const double step=lamps_pad::step;
    return {degrees*angle, degrees*std::abs(t.helix_dz),
            radial>1.e-9 ? step*std::tan(angle) : NAN,
            radial>1.e-9 ? step*slope/radial : NAN};
}

double ElectronSigma(double driftMM,double diffusion) {
    return diffusion*std::sqrt(driftMM/10.); // mm/sqrt(cm) times sqrt(cm)
}

// Signed circle-normal distance and Z residual at the XY projection.
// Unwrap along the retained points first. For a held-out endpoint the
// adjacent retained point defines the turn, without using measured Z.
Residual Distance(const TPCHelixTrack& t,const Clusters& c,int id,int preceding)
{
    auto angle=[&](int k){return std::atan2(c[k].y-t.helix_cy,c[k].x-t.helix_cx);};
    const double turn=2.*std::acos(-1.);
    double prev=t.phi0, delta=0.;
    for (int j=0;j<preceding;++j) {
        const double a=angle(t.clusterIndices[j]);
        delta+=std::remainder(a-prev,turn);
        prev=a;
    }
    delta+=std::remainder(angle(id)-prev,turn);
    const double s=t.sense*t.helix_r*delta;
    return {std::hypot(c[id].x-t.helix_cx,c[id].y-t.helix_cy)-t.helix_r,
            c[id].z-t.helix_z0-s*std::tan(t.helix_dz)};
}

bool Measure(const TPCHelixTrack& full,const Clusters& clusters,int j,Measurement& m,
             Geometry* geometry=nullptr,const TPCFitOptions& fit={})
{
    TPCHelixTrack reduced;
    reduced.clusterIndices=full.clusterIndices;
    const int id=reduced.clusterIndices.at(j);
    reduced.clusterIndices.erase(reduced.clusterIndices.begin()+j);
    // Recompute even the seed from the retained clusters.
    if (!reduced.Initialize(clusters) || !reduced.FitChi2(clusters,fit)) return false;
    if (geometry) *geometry=LocalGeometry(reduced,clusters[id]);
    m.in=Distance(full,clusters,id,j);
    m.out=Distance(reduced,clusters,id,j);
    return std::isfinite(m.in.xy) && std::isfinite(m.in.z) &&
           std::isfinite(m.out.xy) && std::isfinite(m.out.z);
}

struct Row {
    Long64_t entry;
    int track,cluster,flag,n,changed,added;
    double drift,absPitch;
    Geometry geometry;
    int layer,pads;
    double electronT,electronL;
    Measurement before,after;
};

std::string Study(const char* name,const char* refit,int stride,double readout,
                  const std::string& stem,Long64_t limit,double diffusionT,double diffusionL)
{
    TDirectory::TContext context;
    if (stride<1 || !std::isfinite(readout) || limit<0) return "Invalid sampling or readout settings";
    if (!(diffusionT>=0.) || !(diffusionL>=0.) || !std::isfinite(diffusionT+diffusionL))
        return "Diffusion coefficients must be finite and nonnegative";
    TFile file(name,"READ");
    auto* tree=file.Get<TTree>("tree");
    if (!tree || !tree->GetBranch("patternflag")) return "Expected TPCTracking output with pattern flags";
    const auto* config=file.Get<TNamed>("tracking");
    const auto fit=TPCFitOptions::FromMetadata(config ? config->GetTitle() : "");
    Input a(tree);
    std::unique_ptr<TFile> other;
    std::unique_ptr<Input> b;
    if (*refit) {
        other.reset(TFile::Open(refit,"READ"));
        auto* next=other ? other->Get<TTree>("tree") : nullptr;
        if (!next || !other->Get("refit") || next->GetEntries()!=tree->GetEntries())
            return "Expected matching tracking output with cluster refitting enabled";
        b=std::make_unique<Input>(next);
    }
    const Long64_t entries=limit ? std::min(limit,tree->GetEntries()) : tree->GetEntries();
    std::mt19937 random(3801);
    std::uniform_int_distribution<int> draw(0,stride-1);
    Row row{};
    std::vector<Row> rows;
    int attempted=0,failed=0,addedFailed=0;
    for (row.entry=0;row.entry<entries;++row.entry) {
        if (a.r.SetEntry(row.entry)!=TTreeReader::kEntryValid) return "Unreadable tracking entry";
        if (b && (b->r.SetEntry(row.entry)!=TTreeReader::kEntryValid || *a.event!=*b->event ||
                  *a.flag!=*b->flag || *a.fitted!=*b->fitted || *a.x!=*b->x || *a.y!=*b->y || *a.z!=*b->z))
            return "Inconsistent event or clusters at entry "+std::to_string(row.entry);
        Clusters clusters(a.x->size());
        for (size_t j=0;j<clusters.size();++j) {
            clusters[j].x=a.x->at(j); clusters[j].y=a.y->at(j); clusters[j].z=a.z->at(j);
        }
        size_t offset=0,postOffset=0;
        for (row.track=0;row.track<int(a.counts->size());++row.track) {
            auto t=a.Track(row.track,offset);
            auto post=b ? b->Track(row.track,postOffset) : t;
            row.n=t.clusterIndices.size();
            if (!t.fitted || row.n<6) continue;
            row.flag=t.patternflag;
            row.changed=t.clusterIndices!=post.clusterIndices;
            row.absPitch=std::abs(std::sin(t.helix_dz));
            for (int j=0;j<int(post.clusterIndices.size());++j) {
                row.cluster=post.clusterIndices[j];
                row.added=a.assigned->at(row.cluster)<0;
                if (!row.added && a.assigned->at(row.cluster)!=row.track) return "Moved cluster";
                if (!row.added && draw(random)!=0) continue;
                row.drift=std::abs(clusters.at(row.cluster).z-readout);
                row.layer=a.layer->at(row.cluster);
                row.pads=a.pads->at(row.cluster);
                row.electronT=ElectronSigma(row.drift,diffusionT);
                row.electronL=ElectronSigma(row.drift,diffusionL);
                if (row.added) {
                    // Previously free clusters have no inclusive pre-refit residual.
                    row.before={{NAN,NAN},{NAN,NAN}};
                    if (!Measure(post,clusters,j,row.after,&row.geometry,fit)) { ++addedFailed; continue; }
                } else {
                    ++attempted;
                    auto pos=std::find(t.clusterIndices.begin(),t.clusterIndices.end(),row.cluster);
                    if (pos==t.clusterIndices.end()) return "Inconsistent cluster indices";
                    if (!Measure(t,clusters,pos-t.clusterIndices.begin(),row.before,&row.geometry,fit)) { ++failed; continue; }
                    if (!row.changed) row.after=row.before;
                    else if (!Measure(post,clusters,j,row.after,nullptr,fit)) { ++failed; continue; }
                }
                rows.push_back(row);
            }
        }
        if ((row.entry+1)%500==0) std::cout<<row.entry+1<<"/"<<entries<<" events, "<<rows.size()<<" measurements"<<std::endl;
    }
    if (rows.empty()) return "No usable measurements";
    TFile result((stem+".root").c_str(),"RECREATE");
    if (result.IsZombie()) return "Cannot create residual file";
    TTree samples("residuals","Cluster residuals in mm");
    samples.Branch("entry",&row.entry);
    samples.Branch("track",&row.track); samples.Branch("cluster",&row.cluster);
    samples.Branch("patternflag",&row.flag); samples.Branch("originalCount",&row.n);
    samples.Branch("changed",&row.changed); samples.Branch("added",&row.added);
    samples.Branch("driftMM",&row.drift); samples.Branch("absCosTheta",&row.absPitch);
    samples.Branch("layer",&row.layer); samples.Branch("nPadHits",&row.pads);
    samples.Branch("incidenceDeg",&row.geometry.incidence); samples.Branch("dipDeg",&row.geometry.dip);
    samples.Branch("spanPhiMM",&row.geometry.spanPhi); samples.Branch("spanZMM",&row.geometry.spanZ);
    samples.Branch("electronSigmaTMM",&row.electronT); samples.Branch("electronSigmaLMM",&row.electronL);
    samples.Branch("xyIn",&row.before.in.xy); samples.Branch("xyOut",&row.before.out.xy);
    samples.Branch("zIn",&row.before.in.z); samples.Branch("zOut",&row.before.out.z);
    samples.Branch("xyInAfter",&row.after.in.xy); samples.Branch("xyOutAfter",&row.after.out.xy);
    samples.Branch("zInAfter",&row.after.in.z); samples.Branch("zOutAfter",&row.after.out.z);
    for (auto& sample:rows) { row=sample; if (samples.Fill()<0) return "Cannot write sample"; }
    std::ostringstream log;
    log<<"events="<<entries<<" stride="<<stride<<" readoutMM="<<readout<<" attempted="<<attempted
       <<" failed="<<failed<<" addedFailed="<<addedFailed
       <<" diffusionT="<<diffusionT<<" diffusionL="<<diffusionL;
    std::cout<<log.str()<<std::endl;
    TNamed("input",name).Write(); TNamed("refitted",refit).Write(); TNamed("settings",log.str().c_str()).Write();
    if (samples.Write()<=0 || result.TestBit(TFile::kWriteError)) return "Cannot save residuals";
    return {};
}
}

void TPCPositionResolution(const char* tracked,const char* refitted="",int stride=25,
                           double readoutZ=-600.,Long64_t maxEvents=0,
                           double diffusionT=.120,double diffusionL=.300)
{
    std::filesystem::create_directories(analyzer::figures);
    auto stem=analyzer::figures.string()+"/"+std::filesystem::path(tracked).stem().string()+"_position";
    auto error=tpc_position::Study(tracked,refitted,stride,readoutZ,stem,maxEvents,diffusionT,diffusionL);
    if (error.empty()) error=tpc_position::Plot(stem);
    if (!error.empty()) {
        std::cerr<<"TPCPositionResolution: "<<error<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
