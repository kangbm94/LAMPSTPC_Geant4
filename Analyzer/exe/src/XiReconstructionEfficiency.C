/// @file
/// @brief Measure reconstruction efficiency at each decay stage using a tracked Xi simulation.
/// Save a CSV table and angular efficiency plots for individual cascades and pairs.

#include "../../include/AnalyzerOutput.hh"
// Run in a fresh ROOT session from build/.
// root -l -b -q 'Analyzer/exe/src/XiReconstructionEfficiency.C("Out/xi_tracked.root")'
#include "XiReconstruction.C"
#include "TCanvas.h"
#include "TGraphAsymmErrors.h"
#include "TLegend.h"
#include "TLatex.h"
#include <fstream>
#include <set>
#include <sstream>

namespace xi_eff {
using namespace xi_reco;

enum Stage { Generated, Charged, Fitted, Charge, Dedx, LambdaVertex, LambdaWindow,
             Flight, XiVertex, XiWindow, Count };
const char* labels[Count] = {"Generated","Charged decay","Fitted daughters","Charge signs",
    "dE/dx PID","Lambda vertex","Lambda mass","Positive flight","Xi vertex","Xi mass"};

struct Summary {
    int n[Count]{};
    void Add(int stage) { for (int i=0; i<=stage; ++i) ++n[i]; }
};

struct DaughterInfo {
    int id=0, padLayers=0, ownedLayers=0, track=-1;
    std::string state="absent";
    std::vector<int> allowed;
    double bestError=std::numeric_limits<double>::infinity();
};

struct Side {
    int primary=0, stage=Generated;
    double cosine=0.;
    DaughterInfo d[3]; // baryon, V0 pion, bachelor
};

struct Signals {
    TTreeReader& r;
    Ints offset{r,"SmearedTPCownerOffset"}, contributor{r,"SmearedTPCownerTrackID"};
    Ints padLayer{r,"hitLayer"}, owner{r,"clusterOwnerID"}, layer{r,"clusterLayer"};
    Ints assigned{r,"clusterTrack"};
    int minimum;

    void Inspect(DaughterInfo& d) {
        std::set<int> pads,won;
        bool used=false;
        for (size_t i=0;i<padLayer->size();++i)
            for (int j=offset->at(i);j<offset->at(i+1);++j)
                if (contributor->at(j)==d.id) pads.insert(padLayer->at(i));
        for (size_t i=0;i<owner->size();++i) {
            if (owner->at(i)!=d.id) continue;
            won.insert(layer->at(i));
            used |= assigned->at(i)>=0;
        }
        d.padLayers=pads.size();
        d.ownedLayers=won.size();
        d.state=pads.empty() ? "noPads" : d.padLayers<minimum ? "short" :
            d.ownedLayers<minimum ? "fewOwned" : used ? "mixed" : "unused";
    }
};

Side Inspect(int sign, Truth& truth, Signals& signals, const std::vector<TPCHelixTrack>& tracks,
             const Result& result, double bz, const Cuts& cuts)
{
    Side side;
    for (size_t i=0;i<truth.id->size();++i) {
        if (truth.parent->at(i)!=0 || truth.pdg->at(i)!=sign*3312) continue;
        if (side.primary) throw std::runtime_error("Expected one primary of each Xi charge");
        side.primary=truth.id->at(i);
        const double z=truth.pz->at(i);
        side.cosine=z/std::hypot(truth.px->at(i),truth.py->at(i),z);
    }
    if (!side.primary || !std::isfinite(side.cosine)) throw std::runtime_error("Expected a generated Xi pair");
    for (const auto& [id,d] : truth.daughters) {
        if (d.primaryID!=side.primary) continue;
        const int role=d.parentID==side.primary ? 2 : std::abs(d.pdg)==2212 ? 0 : 1;
        side.d[role].id=id;
    }
    // A partial chain (for example a neutral Lambda decay) is outside
    // the three-daughter denominator. Leave all daughter diagnostics empty.
    for (const auto& d:side.d) if (!d.id) {
        for (auto& partial:side.d) partial=DaughterInfo{};
        return side;
    }
    side.stage=Dedx;
    for (int h=0;h<3;++h) {
        auto& d=side.d[h];
        signals.Inspect(d);
        const auto& gen=truth.daughters.at(d.id);
        int reached=Charged;
        for (int i=0;i<int(tracks.size());++i) {
            if (truth.owner->at(i)!=d.id) continue;
            const auto& track=tracks[i];
            if (d.track<0) { d.track=i; d.state="unfitted"; }
            if (!track.fitted) continue;
            const bool correct=track.ChargeSign(bz)==(h ? -sign : sign);
            const bool allowed=result.pid[i]!=(h ? PID::Proton : PID::Pion);
            const int step=!correct ? Fitted : !allowed ? Charge : Dedx;
            if (step>reached) {
                reached=step; d.track=i;
                d.state=!correct ? "wrongSign" : !allowed ? "pidRejected" : "accepted";
            }
            if (step==Dedx) {
                d.allowed.push_back(i);
                d.bestError=std::min(d.bestError,std::abs(track.Momentum(bz)/gen.pGen-1.));
            }
        }
        side.stage=std::min(side.stage,reached);
    }
    if (side.stage<Dedx) return side;

    // Count each parent once. Split tracks may offer more than one valid combination.
    for (const auto& c:result.cascades) {
        if (truth.Parent(c)!=side.primary) continue;
        side.stage=XiVertex;
        if (std::abs(c.xi.M()-xiMass)<=cuts.xiWindow) { side.stage=XiWindow; break; }
    }
    if (side.stage>=XiVertex) return side;
    // Resolve the first failed cut for chains without a saved cascade.
    for (const auto& c:result.lambdas) {
        if (truth.Parent(c)!=truth.daughters.at(side.d[0].id).parentID) continue;
        side.stage=std::max<int>(side.stage,LambdaVertex);
        if (std::abs(c.lambda.M()-lambdaMass)>cuts.lambdaWindow || c.lambda.P()==0.) continue;
        side.stage=std::max<int>(side.stage,LambdaWindow);
        for (int i:side.d[2].allowed)
            if (CascadeVertex(c,tracks[i]).s<0.) side.stage=Flight;
    }
    return side;
}

void Draw(const std::string& path, const Summary* single, const Summary* pairs)
{
    TCanvas canvas("xiAcceptance","Xi reconstruction",1400,540);
    canvas.Divide(2,1);
    for (int pair=0;pair<2;++pair) {
        auto* pad=canvas.cd(1+pair);
        pad->SetMargin(.13,.05,.15,.19);
        pad->SetGridy();
        const int n=pair ? 5 : 10;
        const auto* counts=pair ? pairs : single;
        auto* frame=pad->DrawFrame(pair ? 0. : -1.,0.,1.,100.);
        frame->GetXaxis()->SetTitle(pair ? "|cos #theta_{#Xi^{-}}|" : "Generated cos #theta_{#Xi}");
        frame->GetYaxis()->SetTitle("Fraction of charged decays (%)");
        for (auto* axis:{frame->GetXaxis(),frame->GetYaxis()}) {
            axis->SetTitleSize(.043); axis->SetLabelSize(.037); axis->CenterTitle();
        }
        frame->GetXaxis()->SetNdivisions(n,false);
        frame->GetYaxis()->SetTitleOffset(1.38);
        TLatex text;
        text.SetNDC(); text.SetTextFont(62); text.SetTextSize(.048);
        text.DrawLatex(.13,.925,pair ? "Both cascades in the same event" : "Single cascade, both charges");
        TLegend key(.125,.818,.95,.905);
        key.SetFillStyle(0);key.SetBorderSize(0);key.SetNColumns(3);key.SetTextSize(.033);
        for (int stage:{Fitted,Dedx,XiWindow}) {
            TGraphAsymmErrors graph;
            const int color=stage==Fitted ? kBlue+1 : stage==Dedx ? kOrange+7 : kTeal+3;
            graph.SetMarkerColor(color);graph.SetLineColor(color);graph.SetLineWidth(2);
            graph.SetMarkerStyle(stage==Fitted ? 20 : stage==Dedx ? 25 : 22);
            graph.SetMarkerSize(1.35);
            for (int j=0;j<n;++j) {
                const int all=counts[j].n[Charged], pass=counts[j].n[stage];
                if (!all) continue;
                const double frac=double(pass)/all;
                const int idx=graph.GetN();
                graph.SetPoint(idx,(pair ? 0. : -1.)+.2*(j+.5),100.*frac);
                graph.SetPointError(idx,0.,0.,100.*(frac-TEfficiency::Wilson(all,pass,.6827,false)),
                                     100.*(TEfficiency::Wilson(all,pass,.6827,true)-frac));
            }
            if (!graph.GetN()) continue;
            auto* line=graph.DrawClone("LP SAME");
            key.AddEntry(line,stage==Fitted ? "All fitted" : stage==Dedx ? "Signs + PID" : "Final mass cuts","lp");
        }
        key.DrawClone();
    }
    canvas.SaveAs(path.c_str());
}

void Run(const std::string& name,double bz,const Cuts& cuts)
{
    TDirectory::TContext context;
    TFile file(name.c_str(),"READ");
    if (!TPCKalmanReader::FieldMatches(file,bz)) throw std::runtime_error("Field differs from the momentum correction field");
    auto* tree=file.Get<TTree>("tree");
    auto* config=file.Get<TNamed>("tracking");
    if (!tree || !config || !tree->GetBranch("G4TrackID") || !tree->GetBranch("SmearedTPCownerOffset"))
        throw std::runtime_error("Expected electron-mode Xi pair tracking output with truth");
    std::istringstream options(config->GetTitle());
    int minimum=0;
    for (std::string s;options>>s;) if (s.rfind("minClusters=",0)==0) minimum=std::stoi(s.substr(12));
    if (!minimum) throw std::runtime_error("Missing minClusters in tracking metadata");
    if (!std::isfinite(bz) || bz==0.) throw std::runtime_error("Need a nonzero field in tesla");
    if (!std::isfinite(cuts.baryonSearch) || cuts.baryonSearch<0.)
        throw std::runtime_error("Baryon search distance must be finite and nonnegative");
    TTreeReader r(tree);
    Fits fits{r};
    Truth truth{r};
    Signals signals{r};
    signals.minimum=minimum;
    Summary all,both,single[10],pairs[5];
    std::filesystem::create_directories(analyzer::figures);
    const auto stem=analyzer::figures.string()+"/"+std::filesystem::path(name).stem().string()+"_xi_efficiency";
    std::ostringstream csv;
    csv<<"entry,eventID,primaryID,pdg,cosTheta,lastPassed";
    for (auto role:{"baryon","pion","bachelor"})
        for (auto key:{"ID","PadLayers","OwnedLayers","TrackIndex","State","MinAbsDpOverP",
                       "D0Gen","PGen","BestFitIndex","PatternFlag","DeltaPOverP"})
            csv<<','<<role<<key;
    csv<<'\n';
    for (Long64_t entry=0;entry<tree->GetEntries();++entry) {
        if (r.SetEntry(entry)!=TTreeReader::kEntryValid) throw std::runtime_error("Cannot read tracking entry");
        const auto tracks=fits.Read();
        const auto result=Reconstruct(tracks,bz,cuts);
        truth.Match(*fits.event,tracks,bz);
        int stage=XiWindow,bin=0;
        for (int sign : {1,-1}) {
            auto side=Inspect(sign,truth,signals,tracks,result,bz,cuts);
            if (sign==1) bin=std::min(4,int(5*std::abs(side.cosine)));
            single[std::clamp(int(5*(1.+side.cosine)),0,9)].Add(side.stage);
            all.Add(side.stage);
            stage=std::min(stage,side.stage);
            csv<<entry<<','<<*fits.event<<','<<side.primary<<','<<sign*3312<<','<<side.cosine<<','<<labels[side.stage];
            for (const auto& d:side.d) {
                csv<<','<<d.id<<','<<d.padLayers<<','<<d.ownedLayers<<','<<d.track<<','<<d.state<<',';
                if (std::isfinite(d.bestError)) csv<<d.bestError;
                if (!d.id) { csv<<",,,,,"; continue; }
                const auto& g=truth.daughters.at(d.id);
                csv<<','<<g.d0Gen<<','<<g.pGen<<','<<g.recoIndex<<','<<g.patternflag<<',';
                if (std::isfinite(g.deltaPOverP)) csv<<g.deltaPOverP;
            }
            csv<<'\n';
        }
        // Opposite truth-matched parents cannot share a track with one owner ID.
        both.Add(stage); pairs[bin].Add(stage);
    }
    printf("%-21s %9s %9s\n","Cumulative cut","Parents","Pairs");
    for (int i=0;i<Count;++i) printf("%-21s %9d %9d\n",labels[i],all.n[i],both.n[i]);
    std::ofstream output(stem+".csv");
    if (!(output<<csv.str())) throw std::runtime_error("Cannot write "+stem+".csv");
    Draw(stem+".png",single,pairs);
    std::cout<<"Wrote "<<stem<<".csv\n";
}
}

void XiReconstructionEfficiency(const char* tracked="Out/xi_tracked.root",double bz=1.,double baryonSearch=100.)
{
    xi_reco::Cuts cuts;
    cuts.baryonSearch=baryonSearch;
    try { xi_eff::Run(tracked,bz,cuts); }
    catch (const std::exception& ex) {
        std::cerr<<"XiReconstructionEfficiency: "<<ex.what()<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
