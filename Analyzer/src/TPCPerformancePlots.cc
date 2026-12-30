#include "../../include/LAMPSPadGeometry.hh"
#include "../include/TPCP20.hh"
#include "../include/TPCParticleID.hh"
#include "../include/TPCPerformance.hh"
#include "TCanvas.h"
#include "TEfficiency.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TParameter.h"
#include "TROOT.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>

namespace tpc_performance {
namespace {
struct Axis {
    const char* key;
    const char* label;
    const char* title;
    int bins;
    double low, high;

    // Include the physical upper endpoint, especially cos(theta) = +1.
    double X(double x) const { return x==high ? high-(high-low)*1.e-12 : x; }
};

struct Slice {
    Axis axis;
    std::vector<Reals> residuals;
    Reals sumX;
    TH1D counts;

    explicit Slice(Axis a, const char* suffix="") : axis(a), residuals(a.bins), sumX(a.bins),
        counts(Form("matchesVs%s%s",a.key,suffix),Form("Matched tracks;%s;Tracks",a.label),a.bins,a.low,a.high) {}

    void Fill(double x, double residual)
    {
        const int bin = counts.Fill(axis.X(x));
        residuals.at(bin-1).push_back(residual);
        sumX.at(bin-1) += x;
    }
};

std::pair<double,double> BootstrapInterval(const Reals& values, std::mt19937& generator)
{
    std::uniform_int_distribution<size_t> pick(0,values.size()-1);
    Reals sample(values.size());
    Reals widths(300);
    for (double& width : widths) {
        for (auto& x : sample) x = values[pick(generator)];
        std::sort(sample.begin(),sample.end());
        width = Width68(sample);
    }
    std::sort(widths.begin(),widths.end());
    return {Quantile(widths,.16),Quantile(widths,.84)};
}

void Text(double x, double y, const char* label, double size, int color=1, int font=42)
{
    TLatex text;
    text.SetNDC();
    text.SetTextFont(font);
    text.SetTextSize(size);
    text.SetTextColor(color);
    text.DrawLatex(x,y,label);
}

TCanvas* Canvas(const char* name, const std::string& title, const std::string& details, int rows=2)
{
    static int serial = 0;
    auto* canvas = new TCanvas(Form("%s_%d",name,++serial),title.c_str(),1360,120+410*rows);
    const double scale = rows==1 ? 1.8 : rows==3 ? .70 : 1.;
    Text(.045,1.-.056*scale,title.c_str(),.036*scale,kBlue+3,62);
    Text(.045,1.-.098*scale,details.c_str(),.024*scale);
    auto* body = new TPad("plots","",.015,.015,.985,1.-.12*scale);
    body->Draw();
    body->Divide(2,rows,.005,.005);
    return canvas;
}

TVirtualPad* Panel(TCanvas* canvas, int number, TH1& hist, bool heat=false, bool logY=false,
                   int xDivisions=505)
{
    auto* body = static_cast<TPad*>(canvas->GetPrimitive("plots"));
    auto* pad = body->cd(number);
    pad->SetMargin(.145,heat ? .155 : .055,.16,.13);
    pad->SetTicks(1,1);
    pad->SetLogy(logY);
    hist.SetStats(false);
    const std::string title = hist.GetTitle();
    hist.SetTitle("");
    for (auto* a : {hist.GetXaxis(),hist.GetYaxis(),hist.GetZaxis()}) {
        a->SetTitleSize(.048);
        a->SetLabelSize(a->GetLabels() ? .065 : .041);
        a->SetTitleOffset(a==hist.GetYaxis() ? 1.32 : 1.13);
        a->SetNdivisions(a==hist.GetXaxis() ? xDivisions : 505);
    }
    if (!heat) {
        pad->SetGridy();
        hist.DrawCopy("AXIS");
    } else hist.DrawCopy("COLZ");
    Text(.145,.915,title.c_str(),.051,kBlack,62);
    return pad;
}

TGraphAsymmErrors* DrawPoints(TVirtualPad* pad, const TGraphAsymmErrors& graph)
{
    // DrawClone uses ROOT's selected pad, which can be the outer canvas in a GUI session.
    auto* points = new TGraphAsymmErrors(graph);
    points->SetBit(TObject::kCanDelete);
    pad->GetListOfPrimitives()->Add(points,"P SAME");
    pad->Modified();
    return points;
}

void Efficiency(TCanvas* c, int panel, TEfficiency& eff, const Axis& a)
{
    eff.SetStatisticOption(TEfficiency::kFWilson);
    eff.Write();
    TH1D frame(Form("effFrame%s",a.key),Form("%s;%s;Efficiency (%%)",a.title,a.label),
               a.bins,a.low,a.high);
    frame.SetMinimum(0.);
    frame.SetMaximum(105.);
    auto* pad = Panel(c,panel,frame);
    TGraphAsymmErrors graph;
    graph.SetName(Form("efficiencyPointsVs%s",a.key));
    for (int i=1; i<=a.bins; ++i) {
        if (!eff.GetTotalHistogram()->GetBinContent(i)) continue;
        const int j = graph.GetN();
        const double w = frame.GetBinWidth(i)/2.;
        graph.SetPoint(j,frame.GetBinCenter(i),100.*eff.GetEfficiency(i));
        graph.SetPointError(j,w,w,100.*eff.GetEfficiencyErrorLow(i),100.*eff.GetEfficiencyErrorUp(i));
    }
    graph.SetMarkerStyle(20);
    graph.SetMarkerColor(kBlue+2);
    graph.SetLineColor(kBlue+2);
    graph.SetLineWidth(2);
    if (graph.GetN()) DrawPoints(pad,graph);
}

TGraphAsymmErrors ResolutionGraph(Slice& slice, std::mt19937& rng, double& ymin, double& ymax,
                                  const char* suffix, int color, int marker)
{
    const auto& a = slice.axis;
    slice.counts.Write();
    TGraphAsymmErrors graph;
    graph.SetName(Form("resolutionVs%s%s",a.key,suffix));
    graph.SetTitle(Form("Central 68%% half-width;%s;Resolution (%%)",a.label));
    graph.SetMarkerStyle(marker);
    graph.SetMarkerColor(color);
    graph.SetLineColor(color);
    graph.SetLineWidth(2);
    for (int bin=1; bin<=a.bins; ++bin) {
        auto& values = slice.residuals[bin-1];
        if (values.size()<10) continue;
        std::sort(values.begin(),values.end());
        const double width = 100.*Width68(values);
        auto [low,high] = BootstrapInterval(values,rng);
        const double x = slice.sumX[bin-1]/values.size();
        const double left = slice.counts.GetBinLowEdge(bin);
        const double right = left+slice.counts.GetBinWidth(bin);
        const int j = graph.GetN();
        graph.SetPoint(j,x,width);
        graph.SetPointError(j,x-left,right-x,std::max(0.,width-100.*low),std::max(0.,100.*high-width));
        ymin = std::min(ymin,std::min(width,100.*low));
        ymax = std::max(ymax,std::max(width,100.*high));
    }
    graph.Write();
    return graph;
}

// Build each graph once so both canvases use identical matches and bootstrap errors.
struct ResolutionPanel {
    Axis axis;
    double ymin=1.e30, ymax=1.;
    TGraphAsymmErrors first, second;

    ResolutionPanel(Slice& slice, std::mt19937& rng, Slice* comparison=nullptr,
                    const char* firstKey="", const char* secondKey="")
        : axis(slice.axis),
          first(ResolutionGraph(slice,rng,ymin,ymax,firstKey,comparison ? kBlue+2 : kTeal+3,20))
    {
        if (comparison)
            second=ResolutionGraph(*comparison,rng,ymin,ymax,secondKey,kOrange+7,22);
    }

    void Draw(TCanvas* c, int panel, const char* firstLabel=nullptr, const char* secondLabel=nullptr) const
    {
        TH1D frame(Form("resFrame%s",axis.key),Form("%s;%s;#sigma_{68}(#Deltap/p) (%%)",axis.title,axis.label),
                   axis.bins,axis.low,axis.high);
        const bool logY = ymin>0. && ymax>15.*ymin;
        frame.SetMinimum(logY ? ymin*.65 : 0.);
        frame.SetMaximum(ymax*(logY ? 1.6 : 1.15));
        auto* pad = Panel(c,panel,frame,false,logY);
        auto* a = first.GetN() ? DrawPoints(pad,first) : nullptr;
        auto* b = second.GetN() ? DrawPoints(pad,second) : nullptr;
        if (!a && !b) Text(.22,.52,"No bins with at least 10 matches",.045);
        if (firstLabel && secondLabel) {
            auto* legend = new TLegend(.54,.887,.955,.98);
            legend->SetBit(TObject::kCanDelete);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->SetTextSize(.041);
            legend->SetNColumns(2);
            legend->SetMargin(.25);
            legend->AddEntry(a,firstLabel,"p");
            legend->AddEntry(b,secondLabel,"p");
            legend->Draw();
        }
    }
};

void Save(TCanvas* c, const std::string& name, const std::string& path)
{
    c->Modified();
    c->Update();
    c->Write(name.c_str());
    c->SaveAs(path.c_str());
    if (gROOT->IsBatch()) delete c;
}

double Outside(const TH1D& hist)
{
    return hist.GetBinContent(0)+hist.GetBinContent(hist.GetNbinsX()+1);
}

void QualityPanel(TCanvas* c, int panel, TH1D& hist, const char* empty,
                  int color=kBlue+2, TH1D* overlay=nullptr)
{
    hist.Write();
    if (overlay) overlay->Write();
    const double peak=std::max(hist.GetMaximum(),overlay ? overlay->GetMaximum() : 0.);
    const bool logY=peak>20.;
    hist.SetMinimum(logY ? .5 : 0.);
    hist.SetMaximum(std::max(1.,peak*(logY ? 2. : 1.2)));
    Panel(c,panel,hist,false,logY);
    if (!hist.GetEntries()) {
        Text(.21,.52,empty,.045);
        return;
    }
    auto line=[](TH1D& h,int ink) {
        h.SetLineWidth(2);
        h.SetLineColor(ink);
        h.SetStats(false);
        h.DrawCopy("HIST SAME");
    };
    line(hist,color);
    if (overlay) line(*overlay,kOrange+7);
    else if (Outside(hist)>0.) Text(.66,.915,Form("%.0f above range",Outside(hist)),.04);
}

// Both estimates use the same winning candidate for each generated primary.
// The normal pFit includes helix fallbacks and cannot stand in for GenFit here.
TCanvas* CompareGenfit(const std::vector<Primary>& rows, const std::string& stem,
                        const std::string& subtitle, const std::vector<Axis>& axes)
{
    Reals helix, genfit;
    TH1D purity("pairedTrackPurity","Track purity;Fraction of clusters from the winning track;Matches",50,0.,1.);
    TH1D hp("pairedHelixPValue","Fit probability;p-value;Matches",50,0.,1.);
    TH1D gp("pairedGenfitPValue","GenFit probability;p-value;Matches",50,0.,1.);
    long long eligible=0;
    auto matched=[](const Primary& row) {
        return row.recoIndex>=0 && row.fitted && std::abs(row.charge)==1. &&
               row.pGen>0. && std::isfinite(row.pHelix);
    };
    auto paired=[&](const Primary& row) {
        return matched(row) && row.genfitStatus==1 && std::isfinite(row.pGenfit);
    };
    for (const auto& row : rows) {
        if (matched(row)) ++eligible;
        if (!paired(row)) continue;
        helix.push_back(row.pHelix/row.pGen-1.);
        genfit.push_back(row.pGenfit/row.pGen-1.);
        FitQuality::FillFraction(purity,row.trackPurity);
        if (std::isfinite(row.pValue) && std::isfinite(row.genfitPValue)) {
            FitQuality::FillFraction(hp,row.pValue);
            FitQuality::FillFraction(gp,row.genfitPValue);
        }
    }
    std::sort(helix.begin(),helix.end());
    std::sort(genfit.begin(),genfit.end());
    const double h=Width68(helix), g=Width68(genfit);
    TParameter<Long64_t>("genfitPairs",genfit.size()).Write();
    TParameter<double>("resolution68PairedHelix",h).Write();
    TParameter<double>("resolution68PairedGenfit",g).Write();
    std::string summary=Form("%zu / %lld unit-charge primary matches with both fits",genfit.size(),eligible);
    if (genfit.size()>1) summary+=Form("     |     68%% half-width     Helix %.2f%%     GenFit %.2f%%",100.*h,100.*g);
    std::cout<<summary<<std::endl;
    auto* c=Canvas("genfitResolutionCanvas","Helix vs GenFit momentum resolution"+subtitle,summary,3);
    std::mt19937 rng(8723);
    std::vector<ResolutionPanel> panels;
    panels.reserve(axes.size());
    for (size_t j=0; j<axes.size(); ++j) {
        Slice before(axes[j],"PairedHelix"), after(axes[j],"PairedGenfit");
        for (const auto& row : rows) {
            if (!paired(row)) continue;
            const double x[]={row.length,double(row.nClusters),row.pGen,row.cosTheta};
            before.Fill(x[j],row.pHelix/row.pGen-1.);
            after.Fill(x[j],row.pGenfit/row.pGen-1.);
        }
        panels.emplace_back(before,rng,&after,"PairedHelix","PairedGenfit");
        // Keep both markers visible even where the two widths nearly coincide.
        panels.back().first.SetMarkerStyle(24);
        panels.back().first.SetMarkerSize(1.55);
        panels.back().Draw(c,j+1,"Helix","GenFit");
    }
    QualityPanel(c,5,purity,"No assigned track purity",kTeal+3);
    QualityPanel(c,6,hp,"No paired fit probabilities",kBlue+2,&gp);
    if (hp.GetEntries()) {
        Text(.59,.915,"Helix",.041,kBlue+2);
        Text(.79,.915,"GenFit",.041,kOrange+7);
    }
    Save(c,"genfitResolutionCanvas",stem+"_resolution_genfit.png");

    // Fall back to the inclusive plot if no bin has enough successful pairs.
    if (std::none_of(panels.begin(),panels.end(),[](const auto& p){ return p.first.GetN()>0; }))
        return nullptr;
    auto* overlay=Canvas("resolutionCanvas","TPC momentum resolution"+subtitle,
                         summary+"     |     68% bootstrap intervals");
    for (size_t i=0;i<panels.size();++i) panels[i].Draw(overlay,i+1,"Helix","GenFit");
    return overlay;
}

// Split only after selecting one candidate per primary. Never promote a
// fragment to replace the selected match just because its p-value is higher.
void ComparePValue(const std::vector<Primary>& rows, const std::string& stem,
                   const std::string& subtitle, const std::vector<Axis>& axes)
{
    auto group = [](double p) {
        if (!(p>=0. && p<=1.) || p==pValueCut) return -1;
        return p>pValueCut ? 0 : 1;
    };
    Reals residuals[2];
    long long excluded = 0;
    for (const auto& row : rows) {
        if (row.recoIndex<0) continue;
        const int i = group(row.pValue);
        if (i<0) ++excluded;
        else residuals[i].push_back(row.deltaPOverP);
    }
    TParameter<double>("pValueCut",pValueCut).Write();
    TParameter<Long64_t>("matchesPValueExcluded",excluded).Write();
    std::string summary;
    for (int i=0; i<2; ++i) {
        auto& values = residuals[i];
        std::sort(values.begin(),values.end());
        const double width = Width68(values);
        const char* suffix = i==0 ? "Above" : "Below";
        TParameter<Long64_t>(Form("matchesPValue%s",suffix),values.size()).Write();
        TParameter<double>(Form("resolution68PValue%s",suffix),width).Write();
        if (i) summary += "      |      ";
        summary += Form("p-value %s 0.01     %zu matches,  ",i==0 ? ">" : "<",values.size());
        if (std::isfinite(width)) summary += Form("68%% half-width %.2f%%",100.*width);
        else summary += "width unavailable";
    }
    std::cout << summary << "     |     " << excluded << " excluded" << std::endl;
    auto* c = Canvas("pValueResolutionCanvas","Momentum resolution by fit probability"+subtitle,summary);
    std::mt19937 rng(7421);
    for (size_t j=0; j<axes.size(); ++j) {
        Slice above(axes[j],"PValueAbove"), below(axes[j],"PValueBelow");
        for (const auto& row : rows) {
            const int i = group(row.pValue);
            if (row.recoIndex<0 || i<0) continue;
            const double x[] = {row.length,double(row.nClusters),row.pGen,row.cosTheta};
            (i==0 ? above : below).Fill(x[j],row.deltaPOverP);
        }
        ResolutionPanel(above,rng,&below,"PValueAbove","PValueBelow")
            .Draw(c,j+1,"p-value > 0.01","p-value < 0.01");
    }
    Save(c,"pValueResolutionCanvas",stem+"_resolution_pvalue.png");
}

TGraph LossCurve(const char* key, const char* label, double mass, int color, int style, double limit)
{
    TGraph curve;
    curve.SetName(key);
    curve.SetTitle(Form("%s in P20;p (GeV/c);Mean dE/dx (keV/cm)",label));
    curve.SetLineColor(color);
    curve.SetLineStyle(style);
    curve.SetLineWidth(2);
    // Avoid the low-velocity region where the Bethe approximation breaks down.
    const double start = .1*mass, end = std::min(limit,1000.*mass);
    for (int i=0; i<=500; ++i) {
        const double p = start*std::pow(end/start,i/500.);
        curve.SetPoint(i,p,tpc_p20::MeanLoss(p,mass));
    }
    curve.Write();
    return curve;
}

// Use measured losses from the selected MC matches, independently of the P20 curves.
constexpr size_t minPidTracks=10;
struct PidBand {
    TH1D counts;
    std::vector<Reals> losses;
    TGraphAsymmErrors medians;

    PidBand(const char* species, const Axis& axis)
        : counts(Form("pidCounts%s",species),Form("%s;Fitted p (GeV/c);Tracks",species),
                 axis.bins,axis.low,axis.high), losses(axis.bins)
    {
        medians.SetName(Form("pidMedian%s",species));
        medians.SetTitle(Form("%s median and central 68%%;Fitted p (GeV/c);dE/dx (keV/cm)",species));
    }

    void Fill(double momentum, double loss)
    {
        const int bin=counts.Fill(momentum);
        if (bin>0 && bin<=counts.GetNbinsX()) losses[bin-1].push_back(loss);
    }

    void Summarize()
    {
        counts.Write();
        for (int i=0; i<counts.GetNbinsX(); ++i) {
            auto& values=losses[i];
            if (values.size()<minPidTracks) continue;
            std::sort(values.begin(),values.end());
            const double m=Quantile(values,.5);
            const int j=medians.GetN();
            medians.SetPoint(j,counts.GetBinCenter(i+1),m);
            medians.SetPointError(j,0.,0.,m-Quantile(values,.16),Quantile(values,.84)-m);
        }
    }
};

// Distance between the two band centers in units of their average width.
// Both samples are sorted so the tail-resistant estimate uses the same quantiles as resolution.
std::pair<double,double> PidSeparation(const Reals& pion, const Reals& proton)
{
    auto sigma=[](const Reals& data) {
        return data.front()==data.back() ? 0. : TMath::RMS(data.begin(),data.end());
    };
    const double sd=.5*(sigma(pion)+sigma(proton));
    const double width=.5*(Width68(pion)+Width68(proton));
    return {sd>0. ? std::abs(TMath::Mean(pion.begin(),pion.end())-TMath::Mean(proton.begin(),proton.end()))/sd : missing,
            width>0. ? std::abs(Quantile(pion,.5)-Quantile(proton,.5))/width : missing};
}

// Evaluate the same two mass hypotheses as the tracker before momentum correction.
// MC labels determine only the two denominators, never the score.
void PidRates(TCanvas* c, const std::vector<Primary>& rows, const Axis& axis)
{
    TEfficiency protons("pidProtonEfficiency",";Helix p (GeV/c);Proton efficiency",axis.bins,axis.low,axis.high);
    TEfficiency pions("pidPionMisID",";Helix p (GeV/c);Pion misidentification",axis.bins,axis.low,axis.high);
    Reals p, pi;
    for (const auto& row:rows) {
        if (row.recoIndex<0 || (row.pdg!=2212 && std::abs(row.pdg)!=211)) continue;
        const double score=TPCParticleID::ProtonScore(row.dEdx,row.pHelix,TPCGeometryManager::P20);
        if (!std::isfinite(score)) continue;
        const bool proton=row.pdg==2212;
        (proton ? p : pi).push_back(score);
        (proton ? protons : pions).Fill(score>0.,axis.X(row.pHelix));
    }

    TH1D rates("pidRates","Default PID;Helix p (GeV/c);Selected as proton (%)",axis.bins,axis.low,axis.high);
    rates.SetMinimum(0.);
    rates.SetMaximum(105.);
    auto* pad=Panel(c,3,rates);
    auto* legend=new TLegend(.38,.885,.95,.98);
    legend->SetBit(TObject::kCanDelete);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetNColumns(2);
    legend->SetTextSize(.039);
    auto draw=[&](TEfficiency& e, const char* label, int color, int marker) {
        e.SetStatisticOption(TEfficiency::kFWilson);
        e.Write();
        TGraphAsymmErrors points;
        for (int i=1;i<=axis.bins;++i) {
            if (e.GetTotalHistogram()->GetBinContent(i)<minPidTracks) continue;
            const int j=points.GetN();
            const double w=.5*rates.GetBinWidth(i);
            points.SetPoint(j,rates.GetBinCenter(i),100.*e.GetEfficiency(i));
            points.SetPointError(j,w,w,100.*e.GetEfficiencyErrorLow(i),100.*e.GetEfficiencyErrorUp(i));
        }
        points.SetMarkerStyle(marker);
        points.SetMarkerColor(color);
        points.SetLineColor(color);
        if (points.GetN()) legend->AddEntry(DrawPoints(pad,points),label,"p");
    };
    draw(protons,"p efficiency",kBlue+2,20);
    draw(pions,"#pi #rightarrow p mis-ID",kOrange+7,22);
    if (legend->GetNRows()) legend->Draw();
    else {
        delete legend;
        Text(.21,.52,"No bins with enough matches",.043);
    }

    TH1D frame("pidRocFrame","PID threshold scan;Pion misidentification (%);Proton efficiency (%)",100,0.,100.);
    frame.SetMinimum(0.);
    frame.SetMaximum(105.);
    Panel(c,4,frame);
    if (p.size()<minPidTracks || pi.size()<minPidTracks) {
        Text(.21,.52,"Need more matches of both species",.043);
        return;
    }
    // Walk down the sorted scores, accepting all ties together. Include overflow tracks.
    std::sort(p.begin(),p.end());
    std::sort(pi.begin(),pi.end());
    TGraph roc, nominal;
    roc.SetName("pidROC");
    roc.SetTitle("PID threshold scan;Pion misidentification (%);Proton efficiency (%)");
    roc.SetPoint(0,0.,0.);
    auto accepted=[](const Reals& v, size_t i){ return 100.*(v.size()-i)/v.size(); };
    auto positive=[&](const Reals& v){ return accepted(v,std::upper_bound(v.begin(),v.end(),0.)-v.begin()); };
    nominal.SetName("pidDefaultPoint");
    nominal.SetTitle("Default PID;Pion misidentification (%);Proton efficiency (%)");
    nominal.SetPoint(0,positive(pi),positive(p));
    size_t i=p.size(), j=pi.size();
    while (i || j) {
        const double score=!i ? pi[j-1] : !j ? p[i-1] : std::max(p[i-1],pi[j-1]);
        while (i && p[i-1]==score) --i;
        while (j && pi[j-1]==score) --j;
        roc.SetPoint(roc.GetN(),accepted(pi,j),accepted(p,i));
    }
    roc.SetLineColor(kBlue+2);
    roc.SetLineWidth(2);
    roc.Write();
    roc.DrawClone("L SAME");
    nominal.SetMarkerStyle(20);
    nominal.SetMarkerSize(1.3);
    nominal.SetMarkerColor(kOrange+7);
    nominal.Write();
    nominal.DrawClone("P SAME");
    Text(.32,.36,Form("Default: %.2f%% p efficiency",positive(p)),.042,kOrange+7);
    Text(.32,.29,Form("%.2f%% #pi #rightarrow p mis-ID",positive(pi)),.042,kOrange+7);
}

void PlotPid(PidBand& pion, PidBand& proton, const std::vector<Primary>& rows,
             const Axis& axis, const std::string& subtitle, const std::string& stem)
{
    pion.Summarize();
    proton.Summarize();
    const auto& bins=pion.counts;
    TGraphAsymmErrors standard, robust;
    standard.SetName("pidSeparationVsPFit");
    robust.SetName("pidSeparation68VsPFit");
    standard.SetTitle("Mean separation / average standard deviation;Fitted p (GeV/c);Separation power");
    robust.SetTitle("Median separation / average central 68% half-width;Fitted p (GeV/c);Separation power");
    std::mt19937 rng(6314);
    double top=3.;
    for (int i=0; i<bins.GetNbinsX(); ++i) {
        const auto& a=pion.losses[i];
        const auto& b=proton.losses[i];
        if (a.size()<minPidTracks || b.size()<minPidTracks) continue;
        const auto [s,r]=PidSeparation(a,b);
        Reals sampleA(a.size()),sampleB(b.size()),sBoot,rBoot;
        auto resample=[&](const Reals& data, Reals& sample) {
            std::uniform_int_distribution<size_t> pick(0,data.size()-1);
            for (auto& x:sample) x=data[pick(rng)];
            std::sort(sample.begin(),sample.end());
        };
        for (int j=0; j<300; ++j) {
            resample(a,sampleA);
            resample(b,sampleB);
            const auto [u,v]=PidSeparation(sampleA,sampleB);
            if (std::isfinite(u)) sBoot.push_back(u);
            if (std::isfinite(v)) rBoot.push_back(v);
        }
        auto point=[&](TGraphAsymmErrors& g, double value, Reals& boot) {
            if (!std::isfinite(value) || boot.empty()) return;
            std::sort(boot.begin(),boot.end());
            const int j=g.GetN();
            const double w=.5*bins.GetBinWidth(i+1);
            g.SetPoint(j,bins.GetBinCenter(i+1),value);
            g.SetPointError(j,w,w,std::max(0.,value-Quantile(boot,.16)),std::max(0.,Quantile(boot,.84)-value));
            top=std::max(top,value+g.GetErrorYhigh(j));
        };
        point(standard,s,sBoot);
        point(robust,r,rBoot);
    }

    auto* c=Canvas("pidSeparationCanvas","TPC proton / pion PID separation"+subtitle,
        "Separation = distance between centers / average width   |   PID uses dE/dx and helix momentum   |   Matched primaries");
    auto panel=[&](int index, const char* title, TGraphAsymmErrors& first, TGraphAsymmErrors& second,
                   const char* firstLabel, const char* secondLabel, double low, double high) {
        TH1D frame(Form("pidFrame%d",index),title,bins.GetNbinsX(),0.,bins.GetXaxis()->GetXmax());
        frame.SetMinimum(low);
        frame.SetMaximum(high);
        auto* pad=Panel(c,index,frame,false,index==1,506);
        auto* legend=new TLegend(index==1 ? .61 : .45,.887,.96,.98);
        legend->SetBit(TObject::kCanDelete);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(.041);
        legend->SetNColumns(2);
        auto draw=[&](TGraphAsymmErrors& graph, const char* label, int color, int marker) {
            graph.SetMarkerStyle(marker);
            graph.SetMarkerColor(color);
            graph.SetLineColor(color);
            graph.SetLineWidth(2);
            graph.Write();
            if (graph.GetN()) legend->AddEntry(DrawPoints(pad,graph),label,"p");
        };
        draw(first,firstLabel,index==1 ? kBlue+2 : kTeal+3,20);
        draw(second,secondLabel,index==1 ? kOrange+7 : kViolet+1,22);
        if (first.GetN() || second.GetN()) legend->Draw();
        else {
            delete legend;
            Text(.19,.52,index==1 ? "No bins with enough matched tracks" :
                 "Need both species and a nonzero width",.043);
        }
    };
    double low=1.,high=5.;
    for (const auto* g:{&pion.medians,&proton.medians})
        for (int i=0; i<g->GetN(); ++i) {
            low=std::min(low,g->GetPointY(i)-g->GetErrorYlow(i));
            high=std::max(high,g->GetPointY(i)+g->GetErrorYhigh(i));
        }
    panel(1,"Median and central 68%;Fitted p (GeV/c);dE/dx (keV/cm)",
          pion.medians,proton.medians,"#pi^{#pm}","p",low*.8,high*1.25);
    panel(2,"PID separation;Fitted p (GeV/c);Separation power",
          standard,robust,"|#Delta mean| / #bar{#sigma}","|#Delta median| / #bar{#sigma}_{68}",0.,top*1.15);
    PidRates(c,rows,axis);
    Save(c,"pidSeparationCanvas",stem+"_pid_separation.png");
}

void EnergyLoss(const std::vector<Primary>& rows, const Axis& p, const std::string& subtitle,
                const std::string& stem)
{
    // The tracker stores eV/mm. Use equal log intervals in keV/cm to resolve both bands.
    double low = .8, high = 20.;
    for (const auto& row : rows) {
        if (row.recoIndex<0 || !(row.dEdx>0.) || !std::isfinite(row.dEdx)) continue;
        low = std::min(low,.009*row.dEdx);
        high = std::max(high,.011*row.dEdx);
    }
    constexpr int bins = 140;
    double edges[bins+1];
    for (int i=0; i<=bins; ++i) edges[i] = low*std::pow(high/low,double(i)/bins);
    const double limit = 1.2*p.high;
    const Axis pidAxis{"PFit","Fitted p (GeV/c)","Fitted momentum",24,0.,limit};
    PidBand pionBand("Pion",pidAxis),protonBand("Proton",pidAxis);
    TH2D fit("dEdxVsPFit","All matches;Fitted p (GeV/c);dE/dx (keV/cm)",120,0.,limit,bins,edges);
    TH2D gen("dEdxVsPGen","All matches;Generated p (GeV/c);dE/dx (keV/cm)",100,0.,p.high,bins,edges);
    TH2D pion("dEdxVsPFitPion","Charged pions;Fitted p (GeV/c);dE/dx (keV/cm)",120,0.,limit,bins,edges);
    TH2D proton("dEdxVsPFitProton","Protons;Fitted p (GeV/c);dE/dx (keV/cm)",120,0.,limit,bins,edges);
    int overflow = 0;
    for (const auto& row : rows) {
        if (row.recoIndex<0 || !(row.dEdx>0.) || !std::isfinite(row.dEdx)) continue;
        const double loss = .01*row.dEdx;
        fit.Fill(row.pFit,loss);
        gen.Fill(p.X(row.pGen),loss);
        if (std::abs(row.pdg)==211) {
            pion.Fill(row.pFit,loss);
            pionBand.Fill(row.pFit,loss);
        }
        if (row.pdg==2212) {
            proton.Fill(row.pFit,loss);
            protonBand.Fill(row.pFit,loss);
        }
        overflow += row.pFit>=limit;
    }
    const bool mixed = pion.GetEntries()>0 && proton.GetEntries()>0;
    const auto pionCurve = LossCurve("dEdxBetheBlochPion","#pi^{#pm}",.13957039,kBlack,1,limit);
    const auto kaonCurve = LossCurve("dEdxBetheBlochKaon","K^{#pm}",.493677,kMagenta+2,7,limit);
    const auto protonCurve = LossCurve("dEdxBetheBlochProton","p",.938272088,kRed+2,2,limit);
    const std::string details = Form("%.0f matches   |   Color shows tracks per bin   |   Lines show P20 Bethe-Bloch means   |   %d fits above %.3g GeV/c",
                                     fit.GetEntries(),overflow,limit);
    auto* canvas = Canvas("dEdxCanvas","TPC specific energy loss"+subtitle,details,mixed ? 2 : 1);
    int panel = 0;
    for (auto* hist : {&fit,&gen,&pion,&proton}) {
        hist->Write();
        if (!mixed && panel==2) continue;
        auto* pad = Panel(canvas,++panel,*hist,true,true);
        if (hist->GetMaximum()>10.) pad->SetLogz();
        const bool combined = hist==&fit || hist==&gen;
        auto* legend = new TLegend(combined ? .48 : .72,.886,.846,.98);
        legend->SetBit(TObject::kCanDelete);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(.045);
        legend->SetNColumns(combined ? 3 : 1);
        legend->SetMargin(.44);
        auto overlay = [&](const TGraph& curve,const char* label) {
            auto* line = new TGraph(curve);
            line->SetBit(TObject::kCanDelete);
            pad->GetListOfPrimitives()->Add(line,"L SAME");
            legend->AddEntry(line,label,"l");
        };
        if (hist!=&proton) overlay(pionCurve,"#pi^{#pm}");
        if (combined) overlay(kaonCurve,"K^{#pm}");
        if (hist!=&pion) overlay(protonCurve,"p");
        legend->Draw();
        if (!hist->GetEntries()) Text(.25,.52,"No matched tracks",.045);
    }
    Save(canvas,"dEdxCanvas",stem+"_dedx.png");
    PlotPid(pionBand,protonBand,rows,pidAxis,subtitle,stem);
}
}

void GeneratorSummary::Add(int pdg, double px, double py, double pz)
{
    const double pt=std::hypot(px,py), p=std::hypot(pt,pz);
    if (!std::isfinite(p)) throw std::runtime_error("Nonfinite generator momentum");
    ++species[pdg];
    momentum.push_back(p);
    if (p==0.) return; // No direction at rest. Azimuth is also undefined on the beam axis.
    const double deg=180./std::acos(-1.);
    theta.Fill(std::min(std::atan2(pt,pz)*deg,180.-1.e-10));
    cosine.Fill(std::clamp(pz/p,-1.,1.-1.e-12));
    if (pt>0.) {
        const double angle=std::atan2(py,px)*deg;
        phi.Fill(angle>=180. ? -180. : angle);
    }
}

void GeneratorSummary::Plot(const std::string& stem)
{
    const auto limits=std::minmax_element(multiplicity.begin(),multiplicity.end());
    const int lo=multiplicity.empty() ? 0 : *limits.first;
    const int hi=multiplicity.empty() ? 0 : *limits.second;
    TH1D counts("generatorNTracks","Track multiplicity;Generated tracks per event;Events",
                hi-lo+1,lo-.5,hi+.5);
    for (int n : multiplicity) counts.Fill(n);

    const int bins=std::max(1,int(species.size()));
    TH1D pid("generatorPID","Particle species;Particle (PDG code);Primaries",bins,0.,bins);
    auto label=[](int code) -> std::string {
        switch (code) {
            case 211: return "#pi^{+}";
            case -211: return "#pi^{-}";
            case 2212: return "p";
            case -2212: return "#bar{p}";
            case 3312: return "#Xi^{-}";
            case -3312: return "#bar{#Xi}^{+}";
            default: return "";
        }
    };
    int bin=0;
    for (const auto& [code,n] : species) {
        const std::string name=label(code);
        const std::string title=name.empty() ? std::to_string(code) : name+" ("+std::to_string(code)+")";
        pid.GetXaxis()->SetBinLabel(++bin,title.c_str());
        pid.SetBinContent(bin,n);
    }
    pid.SetEntries(momentum.size());
    double high=1.;
    if (!momentum.empty()) high=std::max(high,std::ceil(*std::max_element(momentum.begin(),momentum.end())*10.)/10.);
    TH1D magnitude("generatorP","Momentum magnitude;|p| (GeV/c);Primaries",50,0.,high);
    for (double p : momentum) magnitude.Fill(std::min(p,high*(1.-1.e-12)));

    std::string title="Primary generator";
    if (!mode.empty()) title+="   |   "+mode;
    std::string summary=Form("%zu events     |     %zu primaries     |     %.2f tracks per event on average",
                             multiplicity.size(),momentum.size(),counts.GetMean());
    if (!seed.empty()) summary+="     |     Seed "+seed;
    auto* canvas=Canvas("generatorCanvas",title,summary,3);
    auto plot=[&](int panel,TH1D& hist,int color,bool bars=false) {
        hist.Write();
        if (&hist==&counts && counts.GetNbinsX()<=20)
            for (int i=1;i<=counts.GetNbinsX();++i)
                counts.GetXaxis()->SetBinLabel(i,Form("%d",lo+i-1));
        hist.SetMinimum(0.);
        hist.SetMaximum(std::max(1.,hist.GetMaximum()*(bars ? 1.24 : 1.15)));
        auto* pad=Panel(canvas,panel,hist,false,false,(&hist==&theta || &hist==&phi) ? -306 : 505);
        if (!hist.GetEntries()) {
            Text(.23,.52,"No entries",.045);
            return;
        }
        hist.SetFillColor(color);
        hist.SetLineColor(kBlue+3);
        hist.SetLineWidth(2);
        hist.SetBarWidth(.76);
        hist.SetBarOffset(.12);
        hist.DrawCopy(bars ? "BAR SAME" : "HIST SAME");
        pad->RedrawAxis();
    };
    plot(1,counts,kAzure+1,true);
    plot(2,pid,kTeal-6,true);
    if (bins<=6) for (int i=1; i<=int(species.size()); ++i) {
        const double n=pid.GetBinContent(i);
        TLatex text;
        text.SetTextAlign(21);
        text.SetTextSize(.041);
        text.SetTextFont(42);
        text.DrawLatex(pid.GetBinCenter(i),n+.025*pid.GetMaximum(),
                       Form("%.0f (%.1f%%)",n,100.*n/momentum.size()));
    }
    plot(3,magnitude,kAzure-9);
    plot(4,theta,kAzure-9);
    plot(5,cosine,kAzure-9);
    plot(6,phi,kAzure-9);
    Save(canvas,"generatorCanvas",stem+"_generator.png");
}

void FitQuality::Plot(const std::string& stem)
{
    const std::string details = Form("%.0f helix fits   |   %.0f GenFit probabilities   |   %.0f tracks with purity   |   Includes secondaries",
                                     chi2.GetEntries(),genfitProbability.GetEntries(),purity.GetEntries());
    auto* c = Canvas("fitQualityCanvas","TPC track quality",details,3);
    QualityPanel(c,1,xy,"No saved pulls",kBlue+2,&z);
    if (xy.GetEntries()) {
        Text(.47,.915,Form("XY  (%.0f outside)",Outside(xy)),.04,kBlue+2);
        Text(.73,.915,Form("Z  (%.0f outside)",Outside(z)),.04,kOrange+7);
    }
    QualityPanel(c,2,chi2,"No valid fits");
    QualityPanel(c,3,reduced,"No valid fits");
    QualityPanel(c,4,purity,"No assigned track purity",kTeal+3);
    QualityPanel(c,5,probability,"No helix probabilities available");
    if (probability.GetEntries()) {
        TLine cut;
        cut.SetLineColor(kRed+1);
        cut.SetLineStyle(2);
        cut.SetLineWidth(2);
        cut.DrawLine(pValueCut,probability.GetMinimum(),pValueCut,probability.GetMaximum());
        Text(.66,.915,"p-value cut  0.01",.041,kRed+1);
    }
    QualityPanel(c,6,genfitProbability,"No GenFit probabilities available",kOrange+7);
    Save(c,"fitQualityCanvas",stem+"_fit_quality.png");
}

void Plot(const std::vector<Primary>& rows, const std::string& stem, const std::string& policy,
          double bz, long long different, long long tracks, bool hasGenfit)
{
    double pMax = 1., lMax = 600.;
    int nMax = lamps_pad::nLayers;
    for (const auto& row : rows) {
        pMax = std::max(pMax,std::ceil(row.pGen*10.)/10.);
        lMax = std::max(lMax,std::ceil(row.length/100.)*100.);
        nMax = std::max(nMax,row.nClusters);
    }
    const Axis p{"P","Generated p (GeV/c)","Generated momentum",10,0.,pMax};
    const Axis angle{"CosTheta","Generated cos #theta","Polar angle at production",10,-1.,1.};
    Slice vsP(p), vsCos(angle), vsLength({"Length","Measured track length (mm)","Measured track length",10,0.,lMax}),
          vsN({"Clusters","Clusters per track","Cluster count",(nMax+2)/3,.5,3.*((nMax+2)/3)+.5});
    TEfficiency overall("efficiency","Overall efficiency",1,0.,1.);
    TEfficiency momentum("efficiencyVsP",";Generated p (GeV/c);Efficiency",p.bins,p.low,p.high);
    TEfficiency direction("efficiencyVsCosTheta",";Generated cos #theta;Efficiency",angle.bins,-1.,1.);
    TEfficiency joint("efficiency2D",";Generated p (GeV/c);Generated cos #theta",
                      p.bins,p.low,p.high,angle.bins,-1.,1.);
    TH2D response("momentumResponse","Momentum response;Generated p (GeV/c);Fitted p (GeV/c)",
                  60,0.,pMax,72,0.,1.2*pMax);
    Reals residuals;
    int overflow = 0;
    for (const auto& row : rows) {
        const bool found = row.recoIndex>=0;
        overall.Fill(found,.5);
        momentum.Fill(found,p.X(row.pGen));
        direction.Fill(found,angle.X(row.cosTheta));
        joint.Fill(found,p.X(row.pGen),angle.X(row.cosTheta));
        if (!found) continue;
        residuals.push_back(row.deltaPOverP);
        vsP.Fill(row.pGen,row.deltaPOverP);
        vsCos.Fill(row.cosTheta,row.deltaPOverP);
        vsLength.Fill(row.length,row.deltaPOverP);
        vsN.Fill(row.nClusters,row.deltaPOverP);
        response.Fill(p.X(row.pGen),row.pFit);
        overflow += row.pFit>=1.2*pMax;
    }
    overall.SetStatisticOption(TEfficiency::kFWilson);
    joint.SetStatisticOption(TEfficiency::kFWilson);
    overall.Write();
    joint.Write();
    response.Write();
    std::sort(residuals.begin(),residuals.end());
    const double width = Width68(residuals), bias = Quantile(residuals,.5);
    TParameter<double>("resolution68",width).Write();
    TParameter<double>("medianBias",bias).Write();
    TParameter<Long64_t>("differentOwners",different).Write();
    TParameter<Long64_t>("recoTracks",tracks).Write();

    std::string sample = "charged primaries";
    if (!rows.empty()) {
        const int pdg = std::abs(rows.front().pdg);
        if (std::all_of(rows.begin(),rows.end(),[&](const auto& row){return std::abs(row.pdg)==pdg;}))
            sample = pdg==211 ? "pions" : pdg==2212 ? "protons" : Form("|PDG| = %d",pdg);
    }
    const std::string subtitle = Form("   |   %s,  %s voting,  %g T",sample.c_str(),policy.c_str(),bz);
    const std::string title = "TPC tracking efficiency"+subtitle;
    const std::string efficiency = rows.empty() ? "No charged primaries with nonzero momentum" :
        Form("%zu / %zu charged primaries matched   (%.2f%%,  68%% interval %.2f to %.2f%%)",
             residuals.size(),rows.size(),100.*overall.GetEfficiency(1),
             100.*(overall.GetEfficiency(1)-overall.GetEfficiencyErrorLow(1)),
             100.*(overall.GetEfficiency(1)+overall.GetEfficiencyErrorUp(1)));
    const std::string summary = efficiency+Form("     |     %lld / %lld track owners differ",different,tracks);
    const std::string resolution = residuals.size()<2 ? "Too few matches to estimate resolution" :
        Form("Central 68%% half-width %.2f%%     |     Median bias %+.2f%%",100.*width,100.*bias);
    std::cout << title << '\n' << summary << '\n' << resolution << std::endl;

    auto* c = Canvas("efficiencyCanvas",title,summary);
    Efficiency(c,1,momentum,p);
    Efficiency(c,2,direction,angle);
    TH2D map("efficiencyMap","Efficiency (%)   /   blank bins have no primaries;Generated p (GeV/c);Generated cos #theta",
             p.bins,p.low,p.high,angle.bins,-1.,1.);
    for (int x=1; x<=p.bins; ++x) for (int y=1; y<=angle.bins; ++y) {
        const int bin = map.GetBin(x,y);
        map.SetBinContent(bin,joint.GetTotalHistogram()->GetBinContent(bin)>0 ?
                          100.*joint.GetEfficiency(bin) : -1.);
    }
    map.SetMinimum(-.001);
    map.SetMaximum(100.);
    Panel(c,3,map,true);
    response.SetTitle(Form("Momentum response   /   %d above range",overflow));
    Panel(c,4,response,true);
    TLine diagonal;
    diagonal.SetLineStyle(2);
    diagonal.DrawLine(0.,0.,pMax,pMax);
    Save(c,"efficiencyCanvas",stem+"_efficiency.png");

    const std::vector<Axis> axes{vsLength.axis,vsN.axis,p,angle};
    auto* overlay = hasGenfit ? CompareGenfit(rows,stem,subtitle,axes) : nullptr;
    c = overlay ? overlay : Canvas("resolutionCanvas","TPC momentum resolution"+subtitle,
                                  resolution+"     |     68% bootstrap intervals, at least 10 matches per bin");
    // Preserve the inclusive resolutionVs* graphs and counts for ROOT analyses.
    std::mt19937 rng(4721);
    int panel=0;
    for (auto* slice : {&vsLength,&vsN,&vsP,&vsCos}) {
        ResolutionPanel inclusive(*slice,rng);
        if (!overlay) inclusive.Draw(c,++panel);
    }
    Save(c,"resolutionCanvas",stem+"_resolution.png");
    ComparePValue(rows,stem,subtitle,axes);
    EnergyLoss(rows,p,subtitle,stem);
}
}
