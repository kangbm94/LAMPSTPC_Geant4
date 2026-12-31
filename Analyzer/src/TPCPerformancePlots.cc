#include "../../include/LAMPSPadGeometry.hh"
#include "../include/TPCP20.hh"
#include "../include/TPCParticleID.hh"
#include "../include/TPCPerformance.hh"
#include "../include/AnalyzerPlotStyle.hh"
#include "TPaveStats.h"
#include "TCanvas.h"
#include "TDirectory.h"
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
    const Species* species = nullptr;

    void LabelBins(TH1& hist) const
    {
        if (!species) return;
        for (int i=0;i<bins;++i) hist.GetXaxis()->SetBinLabel(i+1,species[i].label);
        hist.GetXaxis()->SetTitle(""); // The canvas heading already identifies the categories.
        hist.GetXaxis()->SetLabelOffset(.022);
        hist.GetXaxis()->LabelsOption("h");
    }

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
    const double height=120.+410.*rows;
    analyzer::PlotHeader(title,details,height);
    auto* body = new TPad("plots","",.005,.005,.995,1.-80./height);
    body->Draw();
    body->Divide(2,rows,.005,.005);
    return canvas;
}

TVirtualPad* Panel(TCanvas* canvas, int number, TH1& hist, bool heat=false, bool logY=false,
                   int xDivisions=505)
{
    auto* body = static_cast<TPad*>(canvas->GetPrimitive("plots"));
    auto* pad = body->cd(number);
    pad->SetMargin(.14,heat ? .155 : .055,.15,.13);
    pad->SetTicks(1,1);
    pad->SetLogy(logY);
    hist.SetStats(false);
    for (auto* a : {hist.GetXaxis(),hist.GetYaxis(),hist.GetZaxis()}) {
        a->SetTitleSize(.048);
        a->SetLabelSize(a->GetLabels() ? .065 : .041);
        a->SetTitleOffset(a==hist.GetYaxis() ? 1.32 : 1.13);
        a->SetNdivisions(a==hist.GetXaxis() ? xDivisions : 505);
    }
    if (heat) analyzer::DrawColorMap(hist);
    else {
        hist.DrawCopy("AXIS");
        // ROOT skips the title for AXIS. Leave room for the legend at right.
        Text(.14,.918,hist.GetTitle(),.049);
    }
    return pad;
}

// The high end of a ROOT palette can be nearly white or nearly black.
int MatrixTextColor(double fraction)
{
    const int last=TColor::GetNumberOfColors()-1;
    const int index=std::lround(std::clamp(fraction,0.,1.)*last);
    const auto* color=gROOT->GetColor(TColor::GetColorPalette(index));
    return color && color->GetGrayscale()<.5 ? kWhite : kBlack;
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

// Categorical bins have no horizontal uncertainty. Print the percentages
// next to the markers so narrow intervals remain readable on a wide scale.
void SpeciesValues(const TGraphAsymmErrors& graph, const TH1& frame, bool logY=false)
{
    TLatex label;
    label.SetTextAlign(21);
    label.SetTextSize(.041);
    label.SetTextColor(graph.GetMarkerColor());
    for (int i=0;i<graph.GetN();++i) {
        const double top=graph.GetPointY(i)+graph.GetErrorYhigh(i);
        const double y=logY ? top*std::pow(frame.GetMaximum()/frame.GetMinimum(),.035)
                            : top+.035*frame.GetMaximum();
        label.DrawLatex(graph.GetPointX(i),y,Form("%.2f",graph.GetPointY(i)));
    }
}

void Efficiency(TCanvas* c, int panel, TEfficiency& eff, const Axis& a)
{
    eff.SetStatisticOption(TEfficiency::kFWilson);
    eff.Write();
    TH1D frame(Form("effFrame%s",a.key),Form("%s;%s;Efficiency (%%)",a.title,a.label),
               a.bins,a.low,a.high);
    frame.SetMinimum(0.);
    frame.SetMaximum(a.species ? 115. : 105.);
    a.LabelBins(frame);
    auto* pad = Panel(c,panel,frame);
    TGraphAsymmErrors graph;
    graph.SetName(Form("efficiencyPointsVs%s",a.key));
    for (int i=1; i<=a.bins; ++i) {
        if (!eff.GetTotalHistogram()->GetBinContent(i)) continue;
        const int j = graph.GetN();
        const double w = a.species ? 0. : frame.GetBinWidth(i)/2.;
        graph.SetPoint(j,frame.GetBinCenter(i),100.*eff.GetEfficiency(i));
        graph.SetPointError(j,w,w,100.*eff.GetEfficiencyErrorLow(i),100.*eff.GetEfficiencyErrorUp(i));
    }
    graph.SetMarkerStyle(20);
    graph.SetMarkerColor(kBlue+2);
    graph.SetLineColor(kBlue+2);
    graph.SetLineWidth(2);
    if (graph.GetN()) DrawPoints(pad,graph);
    if (a.species) SpeciesValues(graph,frame);
}

TGraphAsymmErrors ResolutionGraph(Slice& slice, std::mt19937& rng, double& ymin, double& ymax,
                                  const char* suffix, int color, int marker)
{
    const auto& a = slice.axis;
    a.LabelBins(slice.counts);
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
        graph.SetPointError(j,a.species ? 0. : x-left,a.species ? 0. : right-x,
                            std::max(0.,width-100.*low),std::max(0.,100.*high-width));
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
          first(ResolutionGraph(slice,rng,ymin,ymax,firstKey,kBlue+2,20))
    {
        if (comparison)
            second=ResolutionGraph(*comparison,rng,ymin,ymax,secondKey,kRed+1,22);
    }

    void Draw(TCanvas* c, int panel, const char* firstLabel=nullptr, const char* secondLabel=nullptr) const
    {
        TH1D frame(Form("resFrame%s",axis.key),Form("%s;%s;#sigma_{68}(#Deltap/p) (%%)",axis.title,axis.label),
                   axis.bins,axis.low,axis.high);
        axis.LabelBins(frame);
        const bool logY = ymin>0. && ymax>15.*ymin;
        frame.SetMinimum(logY ? ymin*.65 : 0.);
        frame.SetMaximum(ymax*(logY ? 1.6 : 1.15));
        if (axis.species && logY) frame.GetYaxis()->SetMoreLogLabels();
        auto* pad = Panel(c,panel,frame,false,logY);
        auto* a = first.GetN() ? DrawPoints(pad,first) : nullptr;
        auto* b = second.GetN() ? DrawPoints(pad,second) : nullptr;
        if (axis.species) SpeciesValues(first,frame,logY);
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
    if (overlay) line(*overlay,kRed+1);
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
        return row.recoIndex>=0 && row.fitted &&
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
    std::string summary=Form("%zu / %lld primary matches with both fits",genfit.size(),eligible);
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
    QualityPanel(c,5,purity,"No assigned track purity",kBlue+2);
    QualityPanel(c,6,hp,"No paired fit probabilities",kBlue+2,&gp);
    if (hp.GetEntries()) {
        Text(.59,.915,"Helix",.041,kBlue+2);
        Text(.79,.915,"GenFit",.041,kRed+1);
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

TGraph LossCurve(const char* key, const char* label, double mass, int color, int style,
                 double limit, int z, const char* xLabel, double scale, const TPCParticleID* h=nullptr)
{
    TGraph curve;
    curve.SetName(key);
    curve.SetTitle(Form("%s in P20 (scale %.4g);%s;Expected dE/dx (keV/cm)",label,scale,xLabel));
    curve.SetLineColor(color);
    curve.SetLineStyle(style);
    curve.SetLineWidth(2);
    // At rigidity R, a fully stripped ion has momentum Z*R. Scale the unit-charge
    // stopping power by Z^2 and keep the same beta*gamma range as for protons.
    const double start=h ? .05 : .1*mass/z, end=std::min(limit,1000.*mass/z);
    for (int i=0;i<=500;++i) {
        const double r=start*std::pow(end/start,i/500.);
        curve.SetPoint(i,r,h ? h->ExpectedLoss(r,TPCGeometryManager::P20,scale) :
                                scale*z*z*tpc_p20::MeanLoss(z*r,mass));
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
        : counts(Form("pidCounts%s",species),Form("%s;%s;Tracks",species,axis.label),
                 axis.bins,axis.low,axis.high), losses(axis.bins)
    {
        medians.SetName(Form("pidMedian%s",species));
        medians.SetTitle(Form("%s median and central 68%%;%s;dE/dx (keV/cm)",species,axis.label));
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

// Isolate the binary pion/proton test, even when the actual PID also tested ions.
// MC labels determine only the two denominators, never the score.
void PidRates(TCanvas* c, const std::vector<Primary>& rows, const Axis& axis, double scale)
{
    TEfficiency protons("pidProtonEfficiency",";Helix p/|q| (GeV/c);Proton efficiency",axis.bins,axis.low,axis.high);
    TEfficiency pions("pidPionMisID",";Helix p/|q| (GeV/c);Pion misidentification",axis.bins,axis.low,axis.high);
    Reals p, pi;
    for (const auto& row:rows) {
        if (row.recoIndex<0 || (row.pdg!=2212 && std::abs(row.pdg)!=211)) continue;
        const double rigidity=std::isfinite(row.rigidity) ? row.rigidity : row.pHelix;
        const double score=TPCParticleID::ProtonScore(row.dEdx,rigidity,TPCGeometryManager::P20,scale);
        if (!std::isfinite(score)) continue;
        const bool proton=row.pdg==2212;
        (proton ? p : pi).push_back(score);
        (proton ? protons : pions).Fill(score>0.,axis.X(rigidity));
    }

    TH1D rates("pidRates","Pion/proton test;Helix p/|q| (GeV/c);Selected as proton (%)",axis.bins,axis.low,axis.high);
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
    draw(pions,"#pi #rightarrow p mis-ID",kRed+1,22);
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
    nominal.SetMarkerColor(kRed+1);
    nominal.Write();
    nominal.DrawClone("P SAME");
    Text(.32,.36,Form("Default: %.2f%% p efficiency",positive(p)),.042,kRed+1);
    Text(.32,.29,Form("%.2f%% #pi #rightarrow p mis-ID",positive(pi)),.042,kRed+1);
}

void PlotPid(PidBand& pion, PidBand& proton, const std::vector<Primary>& rows,
             const Axis& axis, const std::string& subtitle, const std::string& stem, double scale)
{
    pion.Summarize();
    proton.Summarize();
    const auto& bins=pion.counts;
    TGraphAsymmErrors standard, robust;
    standard.SetName("pidSeparationVsPFit");
    robust.SetName("pidSeparation68VsPFit");
    standard.SetTitle(Form("Mean separation / average standard deviation;%s;Separation power",axis.label));
    robust.SetTitle(Form("Median separation / average central 68%% half-width;%s;Separation power",axis.label));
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
        Form("Separation = center distance / average width   |   PID uses helix rigidity and calibrated curves (setting %.4g)   |   Matched primaries",scale));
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
        draw(first,firstLabel,kBlue+2,20);
        draw(second,secondLabel,kRed+1,22);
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
    panel(1,Form("Median and central 68%%;%s;dE/dx (keV/cm)",axis.label),
          pion.medians,proton.medians,"#pi^{#pm}","p",low*.8,high*1.25);
    panel(2,Form("PID separation;%s;Separation power",axis.label),
          standard,robust,"|#Delta mean| / #bar{#sigma}","|#Delta median| / #bar{#sigma}_{68}",0.,top*1.15);
    PidRates(c,rows,axis,scale);
    Save(c,"pidSeparationCanvas",stem+"_pid_separation.png");
}

// Ground-truth labels enter only after reconstruction, for monitoring.
void IonPID(const std::vector<Primary>& rows,const std::string& stem)
{
    constexpr int n=std::size(speciesList);
    auto index=[](int pdg) {
        for (int i=0;i<n;++i) if (speciesList[i].pdg==pdg) return i;
        return n;
    };

    TH2D counts("ionPidCounts","Selected species by generated species;Selected;Generated",
                n+2,0,n+2,n,0,n);
    for (int i=0;i<n;++i) {
        counts.GetXaxis()->SetBinLabel(i+1,speciesList[i].label);
        counts.GetYaxis()->SetBinLabel(i+1,speciesList[i].label);
    }
    counts.GetXaxis()->SetBinLabel(n+1,"Other");
    counts.GetXaxis()->SetBinLabel(n+2,"Fail");
    constexpr int bins=110;
    double edges[bins+1];
    for (int i=0;i<=bins;++i) edges[i]=.5*std::pow(4000.,double(i)/bins);
    TH2D loss("ionDedxVsRigidity","Measured specific energy loss;Helix p/|q| (GeV/c);dE/dx (keV/cm)",
              100,0.,2.,bins,edges);
    int correct=0;
    for (const auto& r:rows) {
        if (r.recoIndex<0 || index(r.pdg)==n) continue;
        const int chosen=r.genfitStatus==1 ? index(r.genfitPdg) : n+1;
        counts.Fill(chosen+.5,index(r.pdg)+.5);
        correct+=chosen==index(r.pdg);
        if (r.rigidity>0. && r.dEdx>0.) loss.Fill(r.rigidity,.01*r.dEdx);
    }
    counts.Write();
    loss.Write();
    auto* c=Canvas("ionPidCanvas","Light-ion identification",
                   Form("%d of %.0f matched primaries identified correctly   |   Fail includes unsuccessful GenFit corrections",
                        correct,counts.GetEntries()),1);
    Panel(c,1,loss,true,true);
    counts.GetXaxis()->SetLabelOffset(.015);
    counts.GetXaxis()->LabelsOption("h");
    auto* pad=Panel(c,2,counts,true);
    pad->SetBottomMargin(.20);
    TLatex number;
    number.SetTextFont(62);
    number.SetTextAlign(22);
    number.SetTextSize(.037);
    for (int i=1;i<=n+2;++i) for (int j=1;j<=n;++j) {
        const auto count=counts.GetBinContent(i,j);
        if (!count) continue;
        number.SetTextColor(MatrixTextColor(count/counts.GetMaximum()));
        number.DrawLatex(i-.5,j-.5,Form("%.0f",count));
    }
    Save(c,"ionPidCanvas",stem+"_ion_pid.png");
}

// Compare the two decisions on exactly the same tracks. Keep missing TOF
// separate so that the matched-only accuracy cannot hide a loss of coverage.
void CombinedPID(const std::vector<Primary>& rows,const std::string& stem,bool ionMode)
{
    const int n=ionMode ? int(std::size(speciesList)) : 3;
    auto index=[&](int pdg) {
        for (int i=0;i<n;++i) if (speciesList[i].pdg==pdg) return i;
        return n;
    };
    TH2D loss("pidDEdxMatched","Calibrated dE/dx;Selected;Generated",n+1,0,n+1,n,0,n);
    TH2D joint("pidCombinedMatched","Calibrated dE/dx + TOF;Selected;Generated",n+1,0,n+1,n,0,n);
    TH1D failed("pidCombinedFailed","Missing joint PID;Generated;Tracks",n,0,n);
    for (int i=0;i<n;++i) {
        failed.GetXaxis()->SetBinLabel(i+1,speciesList[i].label);
        for (auto* h:{&loss,&joint}) {
            h->GetXaxis()->SetBinLabel(i+1,speciesList[i].label);
            h->GetYaxis()->SetBinLabel(i+1,speciesList[i].label);
        }
    }
    int a=0,b=0;
    for (const auto& r:rows) {
        const int i=index(r.pdg);
        if (r.recoIndex<0 || i==n) continue;
        if (!r.pidCombinedPdg) { failed.Fill(i+.5); continue; }
        loss.Fill(index(r.pidDEdxPdg)+.5,i+.5);
        joint.Fill(index(r.pidCombinedPdg)+.5,i+.5);
        a+=r.pidDEdxPdg==r.pdg;
        b+=r.pidCombinedPdg==r.pdg;
    }
    failed.Write();
    const double count=joint.GetEntries();
    auto* c=Canvas("combinedPidCanvas","PID before GenFit   |   Percentage by generated species",
        Form("%.0f joint decisions   |   %.0f unavailable   |   Correct on the same tracks:  dE/dx %.2f%%   /   dE/dx + TOF %.2f%%",
             count,failed.GetEntries(),count ? 100.*a/count : 0.,count ? 100.*b/count : 0.),1);
    int panel=0;
    for (auto* h:{&loss,&joint}) {
        h->GetXaxis()->SetBinLabel(n+1,"Other");
        h->Write();
        for (int y=1;y<=n;++y) {
            const double total=h->Integral(1,n+1,y,y);
            if (total>0.) for (int x=1;x<=n+1;++x)
                h->SetBinContent(x,y,100.*h->GetBinContent(x,y)/total);
        }
        h->SetMinimum(0.);
        h->SetMaximum(100.);
        h->GetXaxis()->LabelsOption("h");
        auto* pad=Panel(c,++panel,*h,true);
        pad->SetBottomMargin(.20);
        TLatex label;
        label.SetTextAlign(22);
        label.SetTextSize(.037);
        for (int y=1;y<=n;++y) for (int x=1;x<=n+1;++x) {
            const double pct=h->GetBinContent(x,y);
            if (pct<.05) continue;
            label.SetTextColor(MatrixTextColor(pct/100.));
            label.DrawLatex(x-.5,y-.5,Form("%.1f",pct));
        }
        if (!count) Text(.24,.49,"No joint PID measurements",.048);
    }
    Save(c,"combinedPidCanvas",stem+"_pid_combined.png");
}

void PlotTOF(const std::vector<Primary>& rows, const std::string& stem,
             bool ionMode, double sigmaPs, double rigidityMax)
{
    const int bins=std::ceil(12.*rigidityMax);
    const double limit=bins*.1;
    const Axis axis{"TOFRigidity","Fitted p/|q| (GeV/c)","Valid TOF matches among reconstructed primaries",bins,0.,limit};
    TEfficiency efficiency("tofMatchEfficiency",axis.title,bins,0.,limit);
    TH2D mass("tofMass2VsPOverQ","Mass squared with reconstructed charge;Fitted p/q (GeV/c);m^{2} (GeV^{2}/c^{4})",
              180,-limit,limit,200,ionMode ? -2. : -.8,ionMode ? 52. : 2.);
    TH2D ratio("tofMass2OverQ2VsPOverQ","Mass squared per charge squared;Fitted p/q (GeV/c);m^{2}/q^{2} (GeV^{2}/c^{4})",
               180,-limit,limit,200,-.8,ionMode ? 10. : 2.);
    TH2D velocity("tofBetaVsPOverQ","Flight velocity;Fitted p/q (GeV/c);#beta",
                  180,-limit,limit,150,0.,1.8);
    std::vector<std::map<int,Reals>> samples(bins);
    Long64_t barrel=0,forward=0,failed=0;
    for (const auto& row:rows) {
        if (row.recoIndex<0) continue;
        const auto& tof=row.tof;
        const double x=axis.X(row.pFit/row.fitAbsCharge);
        efficiency.Fill(tof.status==1,x);
        if (!tof.status) { ++failed; continue; }
        if (tof.detector==0) ++barrel;
        else ++forward;
        mass.Fill(tof.pOverQ,tof.mass2);
        ratio.Fill(tof.pOverQ,tof.mass2OverQ2);
        velocity.Fill(tof.pOverQ,tof.beta);
        // Truth labels are used only to compare the measured bands.
        const int bin=efficiency.GetTotalHistogram()->FindFixBin(x)-1;
        if (bin>=0 && bin<bins) samples[bin][std::abs(row.pdg)].push_back(tof.mass2OverQ2);
    }
    const Long64_t total=barrel+forward+failed;
    TParameter<double>("tofSigmaPs",sigmaPs).Write();
    TParameter<double>("tofMatchWindowMM",TOFMatcher::matchWindow).Write();
    TParameter<Long64_t>("tofMatched",barrel+forward).Write();
    TParameter<Long64_t>("tofFailed",failed).Write();
    mass.Write();
    ratio.Write();
    velocity.Write();
    auto* c=Canvas("tofSeparationCanvas","Time-of-flight separation",
                   Form("#sigma_{t} = %g ps    |    %lld BTOF  +  %lld FTOF    |    %lld / %lld failed (%.1f%%)",
                        sigmaPs,barrel,forward,failed,total,total ? 100.*failed/total : 0.));
    auto heat=[&](int panel,TH2D& hist) {
        auto* pad=Panel(c,panel,hist,true);
        if (hist.GetMaximum()>10.) pad->SetLogz();
        if (!hist.GetEntries()) Text(.29,.5,"No valid TOF matches",.045);
    };
    heat(1,mass);
    heat(2,ionMode ? ratio : velocity);
    Efficiency(c,3,efficiency,axis);

    TH1D frame("tofSeparationFrame","TOF separation by median and #sigma_{68};Fitted p/|q| (GeV/c);Separation power",
               bins,0.,limit);
    double ymax=0.;
    TGraphAsymmErrors pionProton,tritonHelium,deuteronAlpha;
    auto compare=[&](TGraphAsymmErrors& graph,int first,int second,const char* name,int color,int marker) {
        graph.SetName(name);
        graph.SetMarkerStyle(marker);
        graph.SetMarkerColor(color);
        graph.SetLineColor(color);
        for (int i=0;i<bins;++i) {
            auto& a=samples[i][first];
            auto& b=samples[i][second];
            if (a.size()<minPidTracks || b.size()<minPidTracks) continue;
            std::sort(a.begin(),a.end());
            std::sort(b.begin(),b.end());
            const double s=PidSeparation(a,b).second;
            if (!std::isfinite(s)) continue;
            ymax=std::max(ymax,s);
            const int j=graph.GetN();
            graph.SetPoint(j,frame.GetBinCenter(i+1),s);
            graph.SetPointError(j,.05,.05,0.,0.);
        }
        graph.Write();
    };
    compare(pionProton,211,2212,"tofSeparation68PionProton",kBlue+2,20);
    if (ionMode) {
        compare(tritonHelium,1000010030,1000020030,"tofSeparation68TritonHe3",kRed+1,21);
        compare(deuteronAlpha,1000010020,1000020040,"tofSeparation68DeuteronHe4",kGreen+2,22);
    }
    frame.SetMinimum(0.);
    frame.SetMaximum(std::max(1.,1.25*ymax));
    auto* pad=Panel(c,4,frame);
    TLegend legend(.165,.735,.924,.86);
    legend.SetNColumns(ionMode ? 3 : 1);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(.044);
    auto show=[&](const TGraphAsymmErrors& g,const char* label) {
        if (g.GetN()) legend.AddEntry(DrawPoints(pad,g),label,"p");
    };
    show(pionProton,"#pi^{#pm} / p");
    show(tritonHelium,"t / ^{3}He");
    show(deuteronAlpha,"d / ^{4}He");
    if (legend.GetNRows()) legend.DrawClone();
    else Text(.23,.5,Form("Need %zu valid matches per species per bin",minPidTracks),.042);
    Save(c,"tofSeparationCanvas",stem+"_tof_separation.png");
}

void EnergyLoss(const std::vector<Primary>& rows, const Axis& generated, const std::string& subtitle,
                const std::string& stem, bool ions, double scale=tpc_p20::defaultDEdxScale)
{
    // The tracker stores eV/mm. Use the same logarithmic energy bins for every species.
    double low=.8, high=20.;
    for (const auto& row:rows) {
        if (row.recoIndex<0 || !(row.dEdx>0.) || !std::isfinite(row.dEdx)) continue;
        low=std::min(low,.009*row.dEdx);
        high=std::max(high,.011*row.dEdx);
    }
    constexpr int bins=140;
    double edges[bins+1];
    for (int i=0;i<=bins;++i) edges[i]=low*std::pow(high/low,double(i)/bins);
    const double limit=1.2*generated.high;
    const char* xLabel=ions ? "p/|q| (GeV/c)" : "p (GeV/c)";
    const Axis pidAxis{"PFit",ions ? "Fitted p/|q| (GeV/c)" : "Fitted p (GeV/c)",
                       ions ? "Fitted rigidity" : "Fitted momentum",24,0.,limit};
    PidBand pionBand("Pion",pidAxis),protonBand("Proton",pidAxis);
    TH2D fit("dEdxVsPFit",Form("All matches;%s;dE/dx (keV/cm)",pidAxis.label),120,0.,limit,bins,edges);
    TH2D gen("dEdxVsPGen",Form("All matches;%s;dE/dx (keV/cm)",generated.label),100,0.,generated.high,bins,edges);

    struct Band {
        int pdg;
        const char *key, *label, *title;
        int color, style;
    };
    const Band bands[]={
        {211,"Pion","#pi^{#pm}","Charged pions",kBlack,1},
        {2212,"Proton","p","Protons",kRed+2,2},
        {1000010020,"Deuteron","d","Deuterons",kBlue+2,1},
        {1000010030,"Triton","t","Tritons",kOrange+7,7},
        {1000020030,"He3","^{3}He","Helium-3",kTeal+4,1},
        {1000020040,"He4","^{4}He","Helium-4",kViolet+1,2},
        {1000030060,"Li6","^{6}Li","Lithium-6",kPink+7,1},
        {1000030070,"Li7","^{7}Li","Lithium-7",kAzure+2,7}
    };
    const size_t n=ions ? std::size(bands) : 2;
    std::vector<TH2D> hist;
    std::vector<TGraph> curves;
    hist.reserve(n);
    curves.reserve(n);
    for (size_t j=0;j<n;++j) {
        const auto& b=bands[j];
        const auto& species=TPCParticleID::Lookup(b.pdg);
        const std::string name=std::string("dEdxVsPFit")+b.key;
        hist.emplace_back(name.c_str(),Form("%s;%s;dE/dx (keV/cm)",b.title,pidAxis.label),
                          120,0.,limit,bins,edges);
        curves.push_back(LossCurve(Form("dEdxBetheBloch%s",b.key),b.label,species.massGeV,
                                   b.color,b.style,limit,species.z,xLabel,scale,&species));
    }
    const auto kaon=LossCurve("dEdxBetheBlochKaon","K^{#pm}",.493677,kMagenta+2,7,limit,1,xLabel,scale);
    int overflow=0;
    for (const auto& row:rows) {
        if (row.recoIndex<0 || !(row.dEdx>0.) || !std::isfinite(row.dEdx)) continue;
        const double loss=.01*row.dEdx;
        const double r=ions ? row.pFit/row.fitAbsCharge : row.pFit;
        fit.Fill(r,loss);
        if (std::abs(row.charge)>0.) gen.Fill(generated.X(ions ? row.pGen/std::abs(row.charge) : row.pGen),loss);
        const int species=std::abs(row.pdg)==211 ? 211 : row.pdg;
        for (size_t j=0;j<n;++j)
            if (species==bands[j].pdg) hist[j].Fill(r,loss);
        if (species==211) pionBand.Fill(r,loss);
        if (species==2212) protonBand.Fill(r,loss);
        overflow+=r>=limit;
    }
    fit.Write();
    gen.Write();
    for (auto& h:hist) h.Write();
    auto draw=[&](TCanvas* c,int panel,TH2D& h,int species=-1) {
        const bool combined=species<0;
        if (combined) h.SetTitle(""); // use the full header for the legend
        auto* pad=Panel(c,panel,h,true,true);
        if (species>=2 || h.GetMaximum()>10.) pad->SetLogz();
        auto* legend=new TLegend(combined ? (ions ? .135 : .48) : .69,.886,
                                 combined && ions ? .987 : .846,.98);
        legend->SetBit(TObject::kCanDelete);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(combined && ions ? .04 : .045);
        legend->SetNColumns(combined ? n+1 : 1);
        legend->SetMargin(.46);
        auto overlay=[&](const TGraph& curve,const char* label) {
            auto* line=new TGraph(curve);
            line->SetBit(TObject::kCanDelete);
            pad->GetListOfPrimitives()->Add(line,"L SAME");
            legend->AddEntry(line,label,"l");
        };
        if (combined) {
            overlay(curves[0],bands[0].label);
            overlay(kaon,"K^{#pm}*");
            for (size_t j=1;j<n;++j) overlay(curves[j],bands[j].label);
        } else overlay(curves[species],bands[species].label);
        legend->Draw();
        if (!h.GetEntries()) Text(.25,.52,"No matched tracks",.045);
    };

    const bool mixed=hist[0].GetEntries()>0 && hist[1].GetEntries()>0;
    const std::string details=Form("%.0f matches   |   * K reference only   |   Calibrated P20 curves (setting %.4g)   |   %d fits above %s = %.3g GeV/c",
                                   fit.GetEntries(),scale,overflow,ions ? "p/|q|" : "p",limit);
    auto* canvas=Canvas("dEdxCanvas","TPC specific energy loss"+subtitle,details,mixed ? 2 : 1);
    draw(canvas,1,fit);
    draw(canvas,2,gen);
    if (mixed) {
        draw(canvas,3,hist[0],0);
        draw(canvas,4,hist[1],1);
    }
    Save(canvas,"dEdxCanvas",stem+"_dedx.png");
    if (ions) {
        auto* ionCanvas=Canvas("ionDedxCanvas","TPC specific energy loss   |   Light ions",
            Form("Grouped by generated species   |   Fitted rigidity uses reconstructed charge   |   Calibrated P20 curves (setting %.4g)",scale),3);
        double commonMax=2.;
        for (size_t j=2;j<n;++j) commonMax=std::max(commonMax,hist[j].GetMaximum());
        for (size_t j=2;j<n;++j) {
            hist[j].SetMinimum(.9);
            hist[j].SetMaximum(commonMax);
            draw(ionCanvas,j-1,hist[j],j);
        }
        Save(ionCanvas,"ionDedxCanvas",stem+"_dedx_ions.png");
    }
    PlotPid(pionBand,protonBand,rows,pidAxis,subtitle,stem,scale);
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
    TH1D pid("generatorPID",bins>6 ? "Particle species;Particle;Primaries" :
             "Particle species;Particle (PDG code);Primaries",bins,0.,bins);
    auto label=[](int code) -> std::string {
        switch (code) {
            case 211: return "#pi^{+}";
            case -211: return "#pi^{-}";
            case 2212: return "p";
            case -2212: return "#bar{p}";
            case 1000010020: return "d";
            case 1000010030: return "t";
            case 1000020030: return "^{3}He";
            case 1000020040: return "^{4}He";
            case 1000030060: return "^{6}Li";
            case 1000030070: return "^{7}Li";
            case 3312: return "#Xi^{-}";
            case -3312: return "#bar{#Xi}^{+}";
            default: return "";
        }
    };
    int bin=0;
    for (const auto& [code,n] : species) {
        const std::string name=label(code);
        const std::string title=name.empty() ? std::to_string(code) : bins>6 ? name : name+" ("+std::to_string(code)+")";
        pid.GetXaxis()->SetBinLabel(++bin,title.c_str());
        pid.SetBinContent(bin,n);
    }
    pid.SetEntries(momentum.size());
    double high=1.;
    if (!momentum.empty()) high=std::max(high,std::ceil(*std::max_element(momentum.begin(),momentum.end())*10.)/10.);
    TH1D magnitude("generatorP","Momentum magnitude;|p| (GeV/c);Primaries",50,0.,high);
    for (double p : momentum) magnitude.Fill(std::min(p,high*(1.-1.e-12)));

    std::string title="Primary generator";
    if (!mode.empty()) title+=" ("+mode+")";
    std::string summary=Form("%zu events,  %zu primaries,  #LTN_{tracks}#GT = %.2f",
                             multiplicity.size(),momentum.size(),counts.GetMean());
    if (!seed.empty()) summary+=",  seed "+seed;
    auto* canvas=Canvas("generatorCanvas",title,summary,3);
    auto* body=static_cast<TPad*>(canvas->GetPrimitive("plots"));
    const auto previousStats=gStyle->GetOptStat();
    gStyle->SetOptStat(1110); // Entries, mean, standard deviation.
    auto plot=[&](int panel,TH1D& hist) {
        auto* pad=body->cd(panel);
        pad->SetMargin(.14,.05,.14,.105);
        pad->SetTicks(1,1);
        const bool categorical=&hist==&pid;
        hist.SetStats(!categorical);
        hist.SetFillStyle(0);
        hist.SetLineColor(kBlue+2);
        hist.SetLineWidth(2);
        hist.GetXaxis()->SetTitleSize(.048);
        hist.GetYaxis()->SetTitleSize(.048);
        hist.GetYaxis()->SetTitleOffset(1.32);
        hist.GetYaxis()->SetLabelSize(.042);
        hist.GetXaxis()->SetLabelSize(categorical ? .058 : .042);
        if (categorical) {
            hist.GetXaxis()->LabelsOption("h");
            hist.GetXaxis()->SetLabelOffset(.015);
            hist.GetXaxis()->SetTitle("");
        }
        if (&hist==&theta || &hist==&phi) hist.GetXaxis()->SetNdivisions(-306);
        hist.Write();
        const double peak=hist.GetMaximum();
        hist.SetMinimum(0.);
        hist.SetMaximum(std::max(1.,peak*(categorical ? 1.23 : 1.38)));
        auto* drawn=hist.DrawCopy("HIST","");
        pad->Update();
        if (auto* stats=dynamic_cast<TPaveStats*>(drawn->FindObject("stats"))) {
            stats->SetOptStat(1110);
            stats->SetX1NDC(.666);
            stats->SetX2NDC(.943);
            stats->SetY1NDC(.714);
            stats->SetY2NDC(.886);
            stats->SetBorderSize(1);
            stats->SetTextFont(42);
            stats->SetFillColor(kWhite);
        }
        if (!hist.GetEntries()) Text(.38,.52,"No entries",.045);
        pad->Modified();
    };
    plot(1,counts);
    plot(2,pid);
    TLatex text;
    text.SetTextAlign(21);
    text.SetTextSize(bins<=6 ? .041 : .034);
    text.SetTextFont(42);
    for (int i=1;i<=int(species.size());++i) {
        const double n=pid.GetBinContent(i);
        text.DrawLatex(pid.GetBinCenter(i),n+.025*pid.GetMaximum(),
                       bins<=6 ? Form("%.0f (%.1f%%)",n,100.*n/momentum.size()) : Form("%.0f",n));
    }
    plot(3,magnitude);
    plot(4,theta);
    plot(5,cosine);
    plot(6,phi);
    canvas->cd();
    gStyle->SetOptStat(previousStats);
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
        Text(.73,.915,Form("Z  (%.0f outside)",Outside(z)),.04,kRed+1);
    }
    QualityPanel(c,2,chi2,"No valid fits");
    QualityPanel(c,3,reduced,"No valid fits");
    QualityPanel(c,4,purity,"No assigned track purity",kBlue+2);
    QualityPanel(c,5,probability,"No helix probabilities available");
    if (probability.GetEntries()) {
        TLine cut;
        cut.SetLineColor(kRed+1);
        cut.SetLineStyle(2);
        cut.SetLineWidth(2);
        cut.DrawLine(pValueCut,probability.GetMinimum(),pValueCut,probability.GetMaximum());
        Text(.66,.915,"p-value cut  0.01",.041,kRed+1);
    }
    QualityPanel(c,6,genfitProbability,"No GenFit probabilities available",kRed+1);
    Save(c,"fitQualityCanvas",stem+"_fit_quality.png");
}

namespace {
// Use the same match selection, efficiency intervals and resolution estimators
// for all charged primaries and for each generated species.
std::vector<Axis> TrackingPlots(const std::vector<Primary>& rows, const std::string& stem,
                                const std::string& subtitle, bool hasGenfit,
                                const std::string& ownerSummary="")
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
    const std::string title = "TPC tracking efficiency"+subtitle;
    const std::string efficiency = rows.empty() ? "No charged primaries with nonzero momentum" :
        Form("%zu / %zu charged primaries matched   (%.2f%%,  68%% interval %.2f to %.2f%%)",
             residuals.size(),rows.size(),100.*overall.GetEfficiency(1),
             100.*(overall.GetEfficiency(1)-overall.GetEfficiencyErrorLow(1)),
             100.*(overall.GetEfficiency(1)+overall.GetEfficiencyErrorUp(1)));
    const std::string summary = efficiency+ownerSummary;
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
    return axes;
}

void SpeciesPlots(const std::vector<Primary>& rows, const std::string& stem,
                  const std::string& settings, bool hasGenfit)
{
    constexpr int n=std::size(speciesList);
    const Axis axis{"Species","Generated species","Tracking efficiency",n,0.,double(n),speciesList};
    TEfficiency efficiency("efficiencyVsSpecies",";Generated species;Efficiency",n,0.,n);
    auto resolutionAxis=axis;
    resolutionAxis.title="Momentum resolution";
    Slice resolution(resolutionAxis);
    auto* directory=gDirectory->mkdir("species");
    if (!directory) throw std::runtime_error("Cannot create species directory");
    for (int i=0;i<n;++i) {
        const auto& species=speciesList[i];
        std::vector<Primary> selected;
        for (const auto& row:rows) {
            if (row.pdg!=species.pdg) continue;
            selected.push_back(row);
            efficiency.Fill(row.recoIndex>=0,i+.5);
            if (row.recoIndex>=0) resolution.Fill(i+.5,row.deltaPOverP);
        }
        if (selected.empty()) continue;
        auto* output=directory->mkdir(species.key);
        if (!output) throw std::runtime_error("Cannot create species output directory");
        TDirectory::TContext context(output);
        TrackingPlots(selected,stem+"_"+species.key,std::string("   |   ")+species.label+settings,hasGenfit);
    }
    auto* c=Canvas("speciesCanvas","TPC performance by generated species"+settings,
        "Efficiency includes missed primaries   |   Resolution uses all matches, including helix fallbacks   |   68% intervals",1);
    Efficiency(c,1,efficiency,axis);
    std::mt19937 rng(4721);
    ResolutionPanel(resolution,rng).Draw(c,2);
    Save(c,"speciesCanvas",stem+"_species.png");
}
}

void Plot(const std::vector<Primary>& rows, const std::string& stem, const std::string& policy,
          double bz, long long different, long long tracks, bool hasGenfit, bool ionMode, double dEdxScale, double tofSigmaPs)
{
    TParameter<double>("dEdxScale",dEdxScale).Write();
    TParameter<Long64_t>("differentOwners",different).Write();
    TParameter<Long64_t>("recoTracks",tracks).Write();

    std::string sample = "charged primaries";
    if (!rows.empty()) {
        const int pdg = std::abs(rows.front().pdg);
        if (std::all_of(rows.begin(),rows.end(),[&](const auto& row){return std::abs(row.pdg)==pdg;}))
            sample = pdg==211 ? "pions" : pdg==2212 ? "protons" : Form("|PDG| = %d",pdg);
    }
    const std::string settings=Form(",  %s voting,  %g T",policy.c_str(),bz);
    const std::string subtitle="   |   "+sample+settings;
    const auto axes=TrackingPlots(rows,stem,subtitle,hasGenfit,
                                  Form("     |     %lld / %lld track owners differ",different,tracks));
    ComparePValue(rows,stem,subtitle,axes);
    double rigidityMax=1.;
    for (const auto& row:rows) {
        if (std::abs(row.charge)>0.)
            rigidityMax=std::max(rigidityMax,std::ceil(10.*row.pGen/std::abs(row.charge))/10.);
    }
    PlotTOF(rows,stem,ionMode,tofSigmaPs,rigidityMax);
    CombinedPID(rows,stem,ionMode);
    if (!ionMode) {
        EnergyLoss(rows,axes[2],subtitle,stem,false,dEdxScale);
        return;
    }
    const Axis rigidity{"Rigidity","Generated p/|q| (GeV/c)","Generated rigidity",10,0.,rigidityMax};
    EnergyLoss(rows,rigidity,subtitle,stem,true,dEdxScale);
    if (hasGenfit) IonPID(rows,stem);
    SpeciesPlots(rows,stem,settings,hasGenfit);
}
}
