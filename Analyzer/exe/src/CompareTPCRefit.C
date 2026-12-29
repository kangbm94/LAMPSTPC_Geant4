/// @file
/// @brief Compare matched events and tracks before and after RefitTPC using stored MC truth.
/// Write plots and CSV tables of momentum resolution, changed tracks and primary matches.

#include "../../include/AnalyzerOutput.hh"
#include "../../include/TPCKalmanReader.hh"
#include "TDirectory.h"
#include "TFile.h"
#include "TNamed.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TH1.h"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

namespace refit_comparison {
struct Sample {
    TTreeReader r;
    TPCKalmanReader kalman{r};
    using I=TTreeReaderValue<std::vector<int>>;
    using D=TTreeReaderValue<std::vector<double>>;
    TTreeReaderValue<int> event{r,"eventID"};
    I flag{r,"patternflag"},fit{r,"trackFitted"},sense{r,"helix_sense"},counts{r,"trackNClusters"},
      owner{r,"trackClusterOwnerID"},assigned{r,"clusterTrack"},clusters{r,"clusterOwnerID"},
      ids{r,"G4TrackID"},pdg{r,"G4TrackPDG"},generated{r,"genTrackID"};
    D quality{r,"trackClusterPurity"},coverage{r,"trackClusterEfficiency"},radius{r,"helix_r"},
      pitch{r,"helix_dz"},px{r,"G4TrackPx"},py{r,"G4TrackPy"},pz{r,"G4TrackPz"},charge{r,"G4TrackCharge"};
    using Votes=TTreeReaderValue<std::vector<long long>>;
    Votes votes{r,"trackClusterOwnerVotes"},total{r,"trackClusterOwnerTotal"};
    std::map<int,int> best;
    explicit Sample(TTree* tree):r(tree) {}
    bool Read(Long64_t entry) {
        if (r.SetEntry(entry)!=TTreeReader::kEntryValid) return false;
        best.clear();
        for (int i=0;i<int(fit->size());++i) {
            int id=owner->at(i);
            if (fit->at(i) && id>0 && (!best.count(id) ||
                tpc_performance::PreferTrack(i,best.at(id),*votes,*total))) best[id]=i;
        }
        return true;
    }
    double Momentum(int i,double bz,double q) {
        if (std::abs(q)==1. && kalman.Status(i)==TPCKalmanResult::Success) return kalman.Momentum(i);
        return TPCHelixTrack::Momentum(bz,q,radius->at(i),pitch->at(i));
    }
};

struct Summary {
    std::vector<double> errors;
    double purity=0., efficiency=0.;
    int wrong=0, tails=0;
    double Add(Sample& s,int i,int j,double bz) {
        const double p=std::hypot(s.px->at(j),s.py->at(j),s.pz->at(j));
        const double q=s.charge->at(j);
        const double err=s.Momentum(i,bz,q)/p-1.;
        errors.push_back(err);
        purity+=s.quality->at(i);
        efficiency+=s.coverage->at(i);
        wrong+=s.sense->at(i)*bz*q>0.;
        tails+=std::abs(err)>.20;
        return err;
    }
    void Write(std::ostream& out,const char* name,const char* status) {
        const auto n=errors.size();
        if (!n) return;
        std::sort(errors.begin(),errors.end());
        auto quantile=[&](double p){
            double x=p*(n-1);
            size_t k=x;
            return errors[k]+(x-k)*(errors[size_t(std::ceil(x))]-errors[k]);
        };
        out<<name<<','<<status<<','<<n<<','<<100.*purity/n<<','<<100.*efficiency/n<<','
           <<100.*quantile(.5)<<','<<50.*(quantile(.84)-quantile(.16))<<','<<tails<<','<<wrong<<'\n';
    }
};

// Use the same tracks on each side. Points outside the visible range still
// contribute to the denominator of the cumulative distribution.
void Draw(const char* title,const Summary (&pair)[2])
{
    gPad->SetMargin(.13,.05,.18,.19);
    gPad->SetGrid();
    gPad->SetLogx();
    auto* axes=gPad->DrawFrame(.5,0.,200.,100.);
    axes->GetXaxis()->SetTitle("Absolute momentum error (%)");
    axes->GetXaxis()->CenterTitle();
    axes->GetXaxis()->SetTitleOffset(1.6);
    axes->GetYaxis()->SetTitle("Tracks within error limit (%)");
    axes->GetYaxis()->SetTitleOffset(1.45);
    TLatex text;
    text.SetNDC(); text.SetTextFont(62); text.SetTextSize(.04);
    text.DrawLatex(.13,.93,Form("%s  (N = %zu)",title,pair[0].errors.size()));
    TLegend legend(.13,.82,.95,.91);
    legend.SetBorderSize(0); legend.SetNColumns(2); legend.SetTextSize(.034);
    for (int i:{0,1}) {
        auto values=pair[i].errors;
        if (values.empty()) continue;
        for (auto& x:values) x=100.*std::abs(x);
        std::sort(values.begin(),values.end());
        TGraph graph;
        for (int j=0;j<=300;++j) {
            const double limit=.5*std::pow(400.,j/300.);
            const auto n=std::upper_bound(values.begin(),values.end(),limit)-values.begin();
            graph.SetPoint(j,limit,100.*n/values.size());
        }
        graph.SetLineColor(i ? kBlue+1 : kOrange+7);
        graph.SetLineStyle(i ? 1 : 2);
        graph.SetLineWidth(3);
        legend.AddEntry(graph.DrawClone("L SAME"),i ? "After refit" : "Before refit","l");
    }
    legend.DrawClone();
}

std::string Run(const char* before,const char* after,double bz)
{
    TDirectory::TContext context;
    TFile in(before,"READ"),out(after,"READ");
    if (!TPCKalmanReader::FieldMatches(in,bz) || !TPCKalmanReader::FieldMatches(out,bz))
        return "Field differs from the momentum correction field";
    auto* first=in.Get<TTree>("tree");
    auto* last=out.Get<TTree>("tree");
    if (!first || !last || !out.Get("refit") || first->GetEntries()!=last->GetEntries() ||
        !std::isfinite(bz) || bz==0.) return "Expected paired tracking files and nonzero axial field";
    for (auto* tree:{first,last})
        for (auto key:{"patternflag","G4TrackID","genTrackID","clusterOwnerID","trackClusterOwnerID"})
            if (!tree->GetBranch(key)) return std::string("Missing branch ")+key;
    Sample a(first), b(last);
    Summary primary[2],changed[2],secondary[2],samePrimary[2],switched[2],allSecondary[2];
    long long generated=0,gained=0,lost=0,added=0,correct=0,refits=0,flips=0,swaps=0,improved=0;
    long long removed=0,transferred=0;
    std::ostringstream rows,changes;
    changes<<"entry,eventID,primaryID,trackBefore,trackAfter,dpOverPBefore,dpOverPAfter\n";
    rows<<"entry,eventID,track,flag,nBefore,nAfter,ownerBefore,ownerAfter,signBefore,signAfter,"
        <<"purityBefore,purityAfter,effBefore,effAfter,pdgBefore,pGenBefore,pBefore,pAfter,removed,added\n";
    for (Long64_t e=0;e<first->GetEntries();++e) {
        if (!a.Read(e) || !b.Read(e) || *a.event!=*b.event || *a.ids!=*b.ids || *a.flag!=*b.flag ||
            *a.fit!=*b.fit || *a.clusters!=*b.clusters || *a.generated!=*b.generated ||
            *a.px!=*b.px || *a.py!=*b.py || *a.pz!=*b.pz || *a.pdg!=*b.pdg)
            return "Inconsistent data at entry "+std::to_string(e);
        // A track can gain and lose clusters without changing its size.
        std::vector<int> losses(a.fit->size()),gains(a.fit->size());
        for (size_t c=0;c<a.assigned->size();++c) {
            const int from=a.assigned->at(c), to=b.assigned->at(c);
            if (from==to) continue;
            if (from>=0) { ++removed; ++losses.at(from); }
            if (to>=0) {
                ++added;
                ++gains.at(to);
                transferred+=from>=0;
                correct+=a.owner->at(to)>0 && a.owner->at(to)==a.clusters->at(c);
            }
        }
        std::map<int,int> truth;
        for (size_t j=0;j<a.ids->size();++j) truth[a.ids->at(j)]=j;
        for (int id:*a.generated) {
            int j=truth.at(id);
            if (!a.charge->at(j) || !std::hypot(a.px->at(j),a.py->at(j),a.pz->at(j))) continue;
            ++generated;
            const bool old=a.best.count(id), now=b.best.count(id);
            gained+=!old && now; lost+=old && !now;
            const int i=old ? a.best.at(id) : -1, k=now ? b.best.at(id) : -1;
            const double x=old ? primary[0].Add(a,i,j,bz) : NAN;
            const double y=now ? primary[1].Add(b,k,j,bz) : NAN;
            if (i==k && (!old || (!losses[i] && !gains[i]))) continue;
            changes<<e<<','<<*a.event<<','<<id<<','<<i<<','<<k<<','<<x<<','<<y<<'\n';
            if (!old || !now) continue;
            auto* sample=i==k ? samePrimary : switched;
            sample[0].Add(a,i,j,bz);
            sample[1].Add(b,k,j,bz);
        }
        for (size_t i=0;i<a.fit->size();++i) {
            const int id=a.owner->at(i);
            const int j=id>0 ? truth.at(id) : -1;
            const double q=j>=0 ? a.charge->at(j) : 1.;
            const double p=j>=0 ? std::hypot(a.px->at(j),a.py->at(j),a.pz->at(j)) : 0.;
            if (a.fit->at(i) && a.flag->at(i)==2 && id==b.owner->at(i) && p>0. && q) {
                allSecondary[0].Add(a,i,j,bz);
                allSecondary[1].Add(b,i,j,bz);
            }
            if (!losses[i] && !gains[i]) continue;
            ++refits;
            const int sign=bz>0. ? -1 : 1;
            rows<<e<<','<<*a.event<<','<<i<<','<<a.flag->at(i)<<','<<a.counts->at(i)<<','<<b.counts->at(i)
                <<','<<id<<','<<b.owner->at(i)<<','<<sign*a.sense->at(i)<<','<<sign*b.sense->at(i)
                <<','<<a.quality->at(i)<<','<<b.quality->at(i)<<','<<a.coverage->at(i)<<','<<b.coverage->at(i)
                <<','<<(j>=0 ? a.pdg->at(j) : 0)<<','<<p<<','<<a.Momentum(i,bz,q)<<','<<b.Momentum(i,bz,q)
                <<','<<losses[i]<<','<<gains[i]<<'\n';
            flips+=a.sense->at(i)!=b.sense->at(i);
            swaps+=id!=b.owner->at(i);
            if (id!=b.owner->at(i) || !(p>0.) || !q) continue;
            const double old=changed[0].Add(a,i,j,bz);
            const double now=changed[1].Add(b,i,j,bz);
            improved+=std::abs(now)<std::abs(old);
            if (a.flag->at(i)==2) {
                secondary[0].Add(a,i,j,bz);
                secondary[1].Add(b,i,j,bz);
            }
        }
    }
    std::ostringstream report;
    report<<"sample,stage,count,meanPurityPct,meanClusterEfficiencyPct,medianBiasPct,width68Pct,errorsOver20Pct,wrongSign\n";
    for (int i:{0,1}) {
        const char* stage=i ? "after" : "before";
        primary[i].Write(report,"matched primary",stage);
        samePrimary[i].Write(report,"refitted primary with same best track",stage);
        switched[i].Write(report,"primary with different best track",stage);
        changed[i].Write(report,"refitted same owner",stage);
        allSecondary[i].Write(report,"secondary Hough same owner",stage);
        secondary[i].Write(report,"refitted secondary Hough same owner",stage);
    }
    std::cout<<report.str()<<"Generated "<<generated<<", gained "<<gained<<", lost "<<lost
             <<", refitted "<<refits<<", owner changes "<<swaps<<", sign changes "<<flips
             <<", removed "<<removed<<", added "<<added<<", transferred "<<transferred
             <<", additions agreeing with original owner "<<correct<<", improved "<<improved<<'\n';
    std::filesystem::create_directories(analyzer::figures);
    const auto stem=analyzer::figures.string()+"/"+std::filesystem::path(after).stem().string();
    if (!(std::ofstream(stem+"_comparison.csv")<<report.str()) ||
        !(std::ofstream(stem+"_primary_changes.csv")<<changes.str()) ||
        !(std::ofstream(stem+"_changed.csv")<<rows.str())) return "Cannot write comparison";
    TCanvas canvas("refitComparison","Paired momentum comparison",1360,520);
    canvas.Divide(2,1);
    canvas.cd(1);
    Draw("Refitted primaries, same best track",samePrimary);
    canvas.cd(2);
    Draw("Refitted secondary Hough tracks, same owner",secondary);
    canvas.SaveAs((stem+"_comparison.png").c_str());
    return {};
}
}

void CompareTPCRefit(const char* before,const char* after,double bz=1.)
{
    const auto error=refit_comparison::Run(before,after,bz);
    if (!error.empty()) {
        std::cerr<<"CompareTPCRefit: "<<error<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
