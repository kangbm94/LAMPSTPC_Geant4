#include "../include/TPCPerformance.hh"
#include "../include/TPCParticleID.hh"
#include "TCanvas.h"
#include "TMarker.h"
#include "TGraphAsymmErrors.h"
#include "TLatex.h"
#include "TParameter.h"
#include "TROOT.h"
#include "TTree.h"
#include <algorithm>
#include <array>
#include <stdexcept>
#include <cmath>

namespace tpc_performance {
namespace {
constexpr double binWidth=.05; // signed helix p/q in GeV/c
constexpr size_t minEntries=20;
constexpr const char* scoreNames[]={"Combined","TOF","dE/dx"};
constexpr const char* scoreKeys[]={"combined","tof","dedx"};
using ScoreSet=std::array<Reals,3>;
using ByHypothesis=std::vector<ScoreSet>;

struct ScorePanel {
    ByHypothesis all;
    std::map<int,ByHypothesis> bins;
    ScoreSet rival;
    size_t correct=0;
    size_t Count() const { return all.empty() ? 0 : all[0][0].size(); }

    void Add(double signedR,size_t truth,const ScoreSet& scores)
    {
        correct=truth;
        const size_t count=scores[0].size();
        all.resize(count);
        auto& interval=bins[int(std::floor(signedR/binWidth))];
        interval.resize(count);
        for (int k=0;k<3;++k) {
            double best=INFINITY;
            for (size_t h=0;h<count;++h) {
                const double s=scores[k][h];
                all[h][k].push_back(s);
                interval[h][k].push_back(s);
                if (h!=truth) best=std::min(best,s);
            }
            rival[k].push_back(best);
        }
    }
};

void ScoreText(double x,double y,const char* message,double size,int color,int font=42)
{
    TLatex t;
    t.SetNDC();
    t.SetTextSize(size);
    t.SetTextFont(font);
    t.SetTextColor(color);
    t.DrawLatex(x,y,message);
}

void ScoreKey(double x,double y,int color,int marker)
{
    TMarker m;
    m.SetMarkerColor(color);
    m.SetMarkerStyle(marker);
    m.SetMarkerSize(1.4);
    m.DrawMarker(x,y);
}

void ScorePoint(TGraphAsymmErrors& g,double x,Reals& values,bool spread)
{
    if (values.empty()) return;
    std::sort(values.begin(),values.end());
    const double y=Quantile(values,.5);
    const int i=g.GetN();
    g.SetPoint(i,x,y);
    if (spread) g.SetPointError(i,0.,0.,y-Quantile(values,.16),Quantile(values,.84)-y);
}

void DrawScores(TGraphAsymmErrors& g,int color,int marker,bool curve)
{
    if (!g.GetN()) return;
    g.SetLineColor(color);
    g.SetLineWidth(2);
    g.SetMarkerColor(color);
    g.SetMarkerStyle(marker);
    g.SetMarkerSize(curve ? .8 : 1.2);
    g.Write();
    g.DrawClone(curve ? "LP SAME" : "P SAME");
}

void ScoreAxes(TH1D& frame,const std::string& title,int k,bool overview=false)
{
    gPad->SetMargin(.14,.045,.178,.128);
    gPad->SetLogy();
    gPad->SetGridy();
    gPad->SetTicks(1,1);
    frame.SetStats(false);
    frame.SetMinimum(k==0 ? .08 : .01);
    frame.SetMaximum(k==1 ? 60. : overview ? 1500. : 5000.);
    frame.GetYaxis()->SetTitle("Score");
    frame.GetYaxis()->SetTitleOffset(1.2);
    for (auto* a:{frame.GetXaxis(),frame.GetYaxis()}) {
        a->SetTitleSize(.048);
        a->SetLabelSize(a->GetLabels() ? .059 : .041);
    }
    if (frame.GetXaxis()->GetLabels()) {
        frame.GetXaxis()->SetLabelOffset(.018);
        frame.GetXaxis()->LabelsOption("h");
    }
    else frame.GetXaxis()->SetNdivisions(505);
    frame.DrawCopy("AXIS");
    ScoreText(.14,.92,title.c_str(),.052,kBlue+3,62);
}

void FinishScores(TCanvas& canvas,const std::string& path)
{
    canvas.Modified();
    canvas.Update();
    canvas.Write();
    canvas.SaveAs(path.c_str());
}

void DrawScorePanels(std::vector<ScorePanel>& panels,const std::string& stem,bool ions,
                     double sigmaPs,size_t plotted)
{
    const int colors[]={kBlue+2,kOrange+7,kTeal+3,kMagenta+1,kAzure+7,kRed+2,kViolet+2,kGreen+2};
    const int markers[]={20,21,22,23,33,34,25,24};
    const int n=panels.size(), rows=n/3;
    const auto paths=PIDScoreFigures();
    const std::string selection=Form("%zu TOF matches   /   %g ps   /   Lower scores are preferred",plotted,sigmaPs);
    {
        TCanvas canvas("pidScores","Pre-fit PID scores",1650,610);
        ScoreText(.035,.92,"PID scores by generated species",.054,kBlue+3,62);
        ScoreText(.035,.842,selection.c_str(),.032,kBlack);
        ScoreKey(.04,.775,kBlue+2,20);
        ScoreText(.055,.764,"True hypothesis",.034,kBlue+2,62);
        ScoreKey(.285,.775,kOrange+7,21);
        ScoreText(.30,.764,"Best other hypothesis",.034,kOrange+7,62);
        ScoreText(.623,.764,"Median and central 68% of tracks",.032,kBlack);
        auto* body=new TPad("scorePlots","",.005,.016,.995,.71);
        body->Draw();
        body->Divide(3,1,.004,.004);
        for (int k=0;k<3;++k) {
            body->cd(k+1);
            TH1D frame("scoreFrame","",n,0,n);
            TGraphAsymmErrors correct,other;
            correct.SetName(Form("pid_%s_true",scoreKeys[k]));
            other.SetName(Form("pid_%s_other",scoreKeys[k]));
            for (int i=0;i<n;++i) {
                frame.GetXaxis()->SetBinLabel(i+1,speciesList[i].label);
                auto& p=panels[i];
                if (!p.Count()) continue;
                ScorePoint(correct,i+.39,p.all[p.correct][k],true);
                ScorePoint(other,i+.61,p.rival[k],true);
            }
            ScoreAxes(frame,scoreNames[k],k,true);
            DrawScores(correct,kBlue+2,20,false);
            DrawScores(other,kOrange+7,21,false);
            if (!plotted) ScoreText(.24,.52,"No eligible TOF matches",.045,kGray+2);
        }
        FinishScores(canvas,stem+paths[0]);
    }
    for (int k=0;k<3;++k) for (bool versusR:{false,true}) {
        const double height=165.+rows*390.;
        const std::string title=std::string(scoreNames[k])+" PID score by "+
                                (versusR ? "signed helix p/q" : "particle hypothesis");
        TCanvas canvas(Form("pidScores_%s_%s",scoreKeys[k],versusR?"pOverQ":"hypothesis"),
                       title.c_str(),1650,int(height));
        ScoreText(.034,1.-51./height,title.c_str(),37./height,kBlue+3,62);
        ScoreText(.034,1.-94./height,selection.c_str(),23./height,kBlack);
        if (versusR) {
            ScoreText(.034,1.-136./height,"Hypothesis",22./height,kGray+2,62);
            for (size_t j=0;j<TPCParticleID::HypothesisCount(1,ions);++j) {
                const char* label=j==0 ? "#pi^{#pm}" : j==1 ? "p / #bar{p}" : speciesList[j+1].label;
                ScoreKey(.14+.067*j,1.-128./height,colors[j],markers[j]);
                ScoreText(.152+.067*j,1.-136./height,label,23./height,colors[j],62);
            }
            ScoreText(.69,1.-136./height,Form("Median per %.2f GeV/c bin, N #geq %zu",binWidth,minEntries),21./height,kGray+2);
        } else {
            ScoreText(.034,1.-136./height,"Median and central 68% of tracks   /   Generated species highlighted in blue",22./height,kGray+2);
        }
        auto* body=new TPad("scorePlots","",.005,.005,.995,1.-158./height);
        body->Draw();
        body->Divide(3,rows,.004,.004);
        for (int i=0;i<n;++i) {
            body->cd(i+1);
            auto& p=panels[i];
            const auto& species=speciesList[i];
            const int nh=TPCParticleID::HypothesisCount(species.pdg,ions);
            double low=0.,high=nh;
            if (versusR) {
                high=.5;
                for (const auto& [bin,v]:p.bins) if (v[0][k].size()>=minEntries)
                    high=std::max(high,std::ceil(std::abs((bin+.5)*binWidth)*5.)/5.);
                if (species.pdg<0) { low=-high; high=0.; }
            }
            TH1D frame("scoreFrame","",versusR ? 100 : nh,low,high);
            if (versusR) frame.GetXaxis()->SetTitle("Helix p/q (GeV/c)");
            else for (int j=0;j<nh;++j) frame.GetXaxis()->SetBinLabel(j+1,
                species.pdg<0 ? (j==0 ? "#pi^{-}" : "#bar{p}") : speciesList[j+1].label);
            ScoreAxes(frame,Form("Generated %s    (N = %zu)",species.label,p.Count()),k);
            if (!p.Count()) {
                ScoreText(.27,.50,"No eligible TOF matches",.045,kGray+2);
                continue;
            }
            if (versusR && std::none_of(p.bins.begin(),p.bins.end(),[k](const auto& entry) {
                return entry.second[0][k].size()>=minEntries;
            })) {
                ScoreText(.24,.50,"Too few tracks per bin",.045,kGray+2);
                continue;
            }
            for (int j=0;j<nh;++j) {
                TGraphAsymmErrors graph;
                graph.SetName(Form("pid_%s_%s_%s_%s",scoreKeys[k],species.key,
                                   TPCParticleID::Species()[j].name,versusR?"pOverQ":"hypothesis"));
                if (versusR) {
                    for (auto& [bin,v]:p.bins) if (v[j][k].size()>=minEntries)
                        ScorePoint(graph,(bin+.5)*binWidth,v[j][k],false);
                    DrawScores(graph,colors[j],markers[j],true);
                } else {
                    ScorePoint(graph,j+.5,p.all[j][k],true);
                    DrawScores(graph,int(p.correct)==j ? kBlue+2 : kGray+2,20,false);
                }
            }
        }
        FinishScores(canvas,stem+paths[1+2*k+int(versusR)]);
    }
}
} // namespace

std::vector<std::string> PIDScoreFigures()
{
    std::vector<std::string> paths{"_pid_scores.png"};
    for (auto key:scoreKeys) {
        const std::string base=std::string("_pid_score_")+key;
        paths.push_back(base+".png");
        paths.push_back(base+"_pq.png");
    }
    return paths;
}

void PlotPIDScores(const std::vector<Primary>& rows,const std::string& stem,bool ionMode,
                   bool pidIons,double scale,double sigmaPs)
{
    std::vector<ScorePanel> panels(ionMode ? std::size(speciesList) : 3);
    TTree tree("pidScoresByTrack","Pre-fit PID scores in signed hypothesis PDG order");
    int event,index,pdg,track;
    double signedR;
    Ints codes;
    ScoreSet scores;
    tree.Branch("eventID",&event);
    tree.Branch("trackID",&track);
    tree.Branch("recoIndex",&index);
    tree.Branch("pdg",&pdg);
    tree.Branch("pOverQ",&signedR);
    tree.Branch("hypothesisPdg",&codes);
    tree.Branch("scoreCombined",&scores[0]);
    tree.Branch("scoreTOF",&scores[1]);
    tree.Branch("scoreDEdx",&scores[2]);
    size_t plotted=0;
    for (const auto& r:rows) {
        if (r.recoIndex<0 || !r.pidCombinedPdg || !r.tof.status) continue;
        const TPCPIDTiming time{r.tof.path,r.tof.time,sigmaPs};
        if (!time.Valid() || !(r.rigidity>0.) || !(r.dEdx>0.)) continue;
        event=r.eventID; index=r.recoIndex; pdg=r.pdg; track=r.trackID;
        signedR=std::copysign(r.rigidity,r.tof.pOverQ);
        const int sign=signedR>0. ? 1 : -1;
        codes.clear();
        for (auto& v:scores) v.clear();
        for (size_t j=0;j<TPCParticleID::HypothesisCount(sign,pidIons);++j) {
            const auto& h=TPCParticleID::Species()[j];
            const auto s=h.Components(r.dEdx,r.rigidity,scale,time);
            codes.push_back(sign*h.absPdg);
            scores[0].push_back(s.Combined());
            scores[1].push_back(s.time);
            scores[2].push_back(s.dEdx);
        }
        if (tree.Fill()<0) throw std::runtime_error("Failed to save PID scores");
        // Only the comparison panels require a tested hypothesis matching the MC label.
        auto truth=std::find(codes.begin(),codes.end(),pdg);
        if (truth==codes.end()) continue;
        for (size_t i=0;i<panels.size();++i) if (speciesList[i].pdg==pdg) {
            panels[i].Add(signedR,truth-codes.begin(),scores);
            ++plotted;
            break;
        }
    }
    if (tree.Write()<=0) throw std::runtime_error("Failed to write PID score tree");
    TParameter<Long64_t>("pidScorePlotted",plotted).Write();
    DrawScorePanels(panels,stem,pidIons,sigmaPs,plotted);
}
}
