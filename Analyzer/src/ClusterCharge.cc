#include "../include/ClusterView.hh"
#include "../include/AnalyzerPlotStyle.hh"
#include "TGraph.h"
#include "TLatex.h"
#include "TROOT.h"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace pad_view::detail {
static void DrawMean(const TProfile& mean)
{
    TGraph profile;
    profile.SetName("meanChargeFraction");
    for (int bin=1;bin<=mean.GetNbinsX();++bin)
        if (mean.GetBinEntries(bin))
            profile.AddPoint(mean.GetBinCenter(bin),mean.GetBinContent(bin));
    profile.SetLineColor(kRed+1);
    profile.SetLineWidth(3);
    if (profile.GetN()) profile.DrawClone("L SAME");
}

TCanvas* DrawCharge(bool open)
{
    TVirtualPad::TContext context;
    auto* cv=dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsCharge"));
    if (!cv && !open) return nullptr;
    const auto first=s.entry-s.entry%ChargeSample::blockSize;
    if (!s.charge || s.charge->first!=first || s.charge->policy.maxZSpan!=s.policy.maxZSpan ||
        s.charge->policy.crossSectors!=s.policy.crossSectors)
        s.charge=std::make_shared<ChargeSample>(first,s);
    auto& data=*s.charge;
    if (!cv) {
        cv=new TCanvas("lampsCharge","LAMPS pad charge sharing",990,740);
        cv->SetCanvasSize(990,740);
        cv->SetMargin(.12,.16,.13,.16);
        cv->SetTicks(1,1);
    }
    cv->cd();
    cv->Clear();
    auto& h=data.counts;
    h.SetStats(false);
    h.SetMinimum(h.GetMaximum()>0. ? .9 : 0.);
    h.GetYaxis()->SetTitleOffset(1.22);
    h.GetZaxis()->SetTitleOffset(1.15);
    cv->SetLogz(h.GetMaximum()>10);
    analyzer::DrawColorMap(h);
    DrawMean(data.mean);
    TGraph chosen;
    chosen.SetName("selectedPadFractions");
    const bool proton=s.InView() && data.IsProton(s.entry,s.selected);
    const bool positiveZ=proton && ChargeSample::PassesZ(s.clusters[s.selected]);
    if (positiveZ) {
        const auto shares=TPCClusterStudy::ChargeShares(s.clusters[s.selected],s.hits);
        if (shares.IsShared()) {
            for (const auto& pad:shares.pads)
                chosen.AddPoint(pad.dx,pad.fraction);
            chosen.SetMarkerColor(kBlack);
            chosen.SetMarkerStyle(24);
            chosen.SetMarkerSize(1.4);
            chosen.DrawClone("P SAME");
        }
    }
    TLatex label;
    label.SetNDC();
    label.SetTextFont(62);
    label.SetTextSize(.034);
    label.DrawLatex(.12,.939,"Proton charge sharing (2+ pads)");
    label.SetTextFont(42);
    label.SetTextSize(.025);
    const char* weight=data.hasEnergy ? (data.hasCounts ? "Electrons or energy" : "Deposited energy")
                                      : (data.hasCounts ? "Electrons" : "No shared charge");
    label.DrawLatex(.12,.88,Form("Entries %lld-%lld    |    z_{cluster} > 0    |    |#Delta z| #leq %g mm    |    Cross-sector %s    |    %s",
        data.first,data.end-1,s.policy.maxZSpan,s.policy.crossSectors?"on":"off",weight));
    label.SetTextColor(kRed+1);
    label.DrawLatex(.54,.94,"Mean fraction");
    label.SetTextColor(kBlack);
    if (chosen.GetN()) label.DrawLatex(.71,.94,Form("#circ  Event %d, cluster %d",s.event,s.selected));
    else if (proton && !positiveZ) label.DrawLatex(.71,.94,"z_{cluster} #leq 0 excluded");
    else if (s.InView()) label.DrawLatex(.71,.94,proton ? "Single pad excluded" : "No proton match");
    if (!h.GetMaximum()) label.DrawLatex(.23,.49,data.hasTruth ?
        "No multi-pad proton clusters in the displayed range" : "Proton identification unavailable for these entries");
    if (!gROOT->IsBatch())
        Button(cv,"Drift intervals","pad_view::Drift()",1300,794,240,Colors{}.band);
    cv->Modified();
    cv->Update();
    return cv;
}

void DriftStudy::SaveTable(const std::string& path) const
{
    std::ofstream out(path);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<"drift_low_mm,drift_high_mm,eligible_clusters,sampled_clusters,sampled_pads,"
         "mean_largest_pad_fraction,central_pads,mean_central_fraction,first_entry,events,seed\n";
    out<<std::setprecision(10);
    for (int i=0;i<intervals;++i) {
        const auto& b=bins[i];
        const int center=b.mean.FindFixBin(0.);
        const double n=b.mean.GetBinEntries(center);
        out<<i*width<<','<<(i+1)*width<<','<<b.available<<','<<b.used<<','<<b.counts.GetEntries()<<',';
        if (b.used) out<<b.sumPeak/b.used;
        out<<','<<n<<',';
        if (n) out<<b.mean.GetBinContent(center);
        out<<','<<first<<','<<end-first<<','<<seed<<'\n';
    }
    out.close();
}

TCanvas* DrawDrift(bool open)
{
    TVirtualPad::TContext context;
    auto* cv=dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsDrift"));
    if (!cv && !open) return nullptr;
    const auto first=s.entry-s.entry%DriftStudy::blockSize;
    if (!s.drift || s.drift->first!=first || s.drift->policy.maxZSpan!=s.policy.maxZSpan ||
        s.drift->policy.crossSectors!=s.policy.crossSectors)
        s.drift=std::make_shared<DriftStudy>(first,s);
    else if (cv) return cv;
    auto& data=*s.drift;
    if (!cv) {
        cv=new TCanvas("lampsDrift","Proton charge sharing by drift length",1620,1030);
        cv->SetCanvasSize(1620,1030);
    }
    cv->cd();
    cv->Clear();
    TLatex text;
    text.SetNDC();
    text.SetTextFont(62);
    text.SetTextSize(.030);
    text.DrawLatex(.035,.953,"Proton charge sharing by drift length");
    text.SetTextFont(42);
    text.SetTextSize(.021);
    text.DrawLatex(.035,.91,Form("Entries %lld-%lld   |   2+ pads   |   %zu clusters per populated interval   |   |#Delta z| #leq %g mm   |   Cross-sector %s",
        data.first,data.end-1,data.perBin,data.policy.maxZSpan,data.policy.crossSectors?"on":"off"));
    text.SetTextColor(kRed+1);
    text.DrawLatex(.736,.957,"Mean charge fraction per offset");
    text.SetTextColor(kBlack);
    auto* body=new TPad("driftBins","",.005,.008,.995,.889);
    body->SetBit(TObject::kCanDelete);
    body->Draw();
    body->Divide(3,2,.002,.002);
    double maximum=2.;
    for (const auto& bin:data.bins) maximum=std::max(maximum,bin.counts.GetMaximum());
    for (int i=0;i<DriftStudy::intervals;++i) {
        auto* pad=body->cd(i+1);
        pad->SetMargin(.14,.17,.14,.135);
        pad->SetTicks(1,1);
        auto& bin=data.bins[i];
        auto& h=bin.counts;
        h.SetStats(false);
        h.SetMinimum(.9);
        h.SetMaximum(maximum);
        h.GetYaxis()->SetTitleOffset(1.24);
        h.GetZaxis()->SetTitleOffset(1.14);
        pad->SetLogz(maximum>10);
        if (bin.used) analyzer::DrawColorMap(h);
        else h.DrawCopy("AXIS");
        text.SetTextFont(62);
        text.SetTextSize(.051);
        text.DrawLatex(.14,.916,Form("%d-%d mm",i*DriftStudy::width,(i+1)*DriftStudy::width));
        text.SetTextFont(42);
        text.SetTextSize(.039);
        text.DrawLatex(.56,.918,Form("%zu eligible clusters",bin.available));
        if (bin.used) DrawMean(bin.mean);
        else text.DrawLatex(.28,.5,data.hasTruth ? "No eligible clusters" : "No track truth available");
    }
    cv->cd();
    cv->Modified();
    cv->Update();
    return cv;
}
} // namespace pad_view::detail

void pad_view::Charge()
{
    auto* cv=detail::DrawCharge(true);
    if (!gROOT->IsBatch()) cv->RaiseWindow();
}

void pad_view::Drift()
{
    auto* cv=detail::DrawDrift(true);
    if (!gROOT->IsBatch()) cv->RaiseWindow();
}
