/// @file
/// @brief Compare single-hit or centroid smearing with the configured diffusion model.
/// Optionally export the measured and expected widths versus drift distance.

#include "../include/ClusterView.hh"
#include "TLatex.h"
#include "TGraph.h"
#include "TLegend.h"
#include "TTree.h"
#include "TFile.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TROOT.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <fstream>
#include <iostream>
#include <sstream>

namespace pad_view::detail {
namespace {
struct DiffusionBin {
    long long n=0;
    double drift=0.,transverse=0.,longitudinal=0.,expectedT=0.,expectedL=0.;
    void Add(int count,double d,double dx,double dy,double dz,double dt,double dl) {
        ++n;
        drift+=d;
        // The cloud stores the mean of N independent electron displacements.
        // Multiplying the squared displacement by N recovers the single-electron variance.
        transverse+=count*(dx*dx+dy*dy)/2.;
        longitudinal+=count*dz*dz;
        expectedT+=dt*dt*d/10.;
        expectedL+=dl*dl*d/10.;
    }
};

} // namespace

TCanvas* DrawDiffusion(const std::string& table)
{
    TDirectory::TContext context;
    TVirtualPad::TContext pad;
    const auto name=SimulationFile();
    if (name.empty()) {
        std::cerr<<"Diffusion requires the matching Geant4 data. Open the simulation file directly.\n";
        return nullptr;
    }
    TFile input(name.c_str(),"READ");
    auto* t=input.Get<TTree>("tree");
    for (auto* key:{"TPCrawX","TPCrawY","TPCrawZ","SmearedTPCrawX","SmearedTPCrawY","SmearedTPCrawZ",
                    "TPCReadoutZ","TPCDiffusionT","TPCDiffusionL"}) {
        if (!t || !t->GetBranch(key)) {
            std::cerr<<"Diffusion needs the original Geant4 file with smearing enabled (missing "<<key<<").\n";
            return nullptr;
        }
    }
    TTreeReader r(t);
    using D=TTreeReaderValue<std::vector<double>>;
    using I=TTreeReaderValue<std::vector<int>>;
    D x(r,"TPCrawX"),y(r,"TPCrawY"),z(r,"TPCrawZ"),sx(r,"SmearedTPCrawX"),
      sy(r,"SmearedTPCrawY"),sz(r,"SmearedTPCrawZ");
    std::unique_ptr<I> source,electrons;
    if (t->GetBranch("SmearedTPCrawSourceIndex")) {
        if (!t->GetBranch("SmearedTPCrawNElectrons"))
            throw std::runtime_error("Missing electron count for smeared raw hits");
        source=std::make_unique<I>(r,"SmearedTPCrawSourceIndex");
        electrons=std::make_unique<I>(r,"SmearedTPCrawNElectrons");
    }
    TTreeReaderValue<double> readout(r,"TPCReadoutZ"),dt(r,"TPCDiffusionT"),dl(r,"TPCDiffusionL");
    DiffusionBin bins[12];
    long long clouds=0;
    std::cout<<"Reading diffusion data from "<<t->GetEntries()<<" events in "<<name<<std::endl;
    for (Long64_t e=0;e<t->GetEntries();++e) {
        if (r.SetEntry(e)!=TTreeReader::kEntryValid ||
            x->size()!=z->size() || y->size()!=z->size() || sx->size()!=sy->size() || sx->size()!=sz->size() ||
            (source ? ((**source).size()!=sx->size() || (**electrons).size()!=sx->size()) : sx->size()!=z->size()))
            throw std::runtime_error("Inconsistent smeared coordinates");
        for (size_t i=0;i<sx->size();++i) {
            const size_t j=source ? (**source).at(i) : i;
            const int count=electrons ? (**electrons).at(i) : 1;
            if (j>=z->size() || count<1) throw std::runtime_error("Invalid smeared hit");
            const double d=std::abs(z->at(j)-*readout);
            if (!(d<1200.)) continue;
            bins[int(d/100.)].Add(count,d,sx->at(i)-x->at(j),sy->at(i)-y->at(j),
                                  sz->at(i)-z->at(j),*dt,*dl);
            ++clouds;
        }
    }
    if (!clouds) { std::cerr<<"No smeared hits in drift range\n"; return nullptr; }
    std::ostringstream csv;
    csv<<"driftLowMM,driftHighMM,clouds,meanDriftMM,rmsTMM,expectedTMM,rmsLMM,expectedLMM\n";
    for (int i=0;i<12;++i) {
        const auto& b=bins[i];
        if (b.n) csv<<100*i<<','<<100*(i+1)<<','<<b.n<<','<<b.drift/b.n<<','
                    <<std::sqrt(b.transverse/b.n)<<','<<std::sqrt(b.expectedT/b.n)<<','
                    <<std::sqrt(b.longitudinal/b.n)<<','<<std::sqrt(b.expectedL/b.n)<<'\n';
    }
    if (!table.empty() && !(std::ofstream(table)<<csv.str()))
        throw std::runtime_error("Cannot save diffusion table "+table);

    auto* cv=dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsDiffusion"));
    if (cv) cv->Clear();
    else cv=new TCanvas("lampsDiffusion","TPC diffusion",1120,520);
    cv->SetCanvasSize(1120,520);
    cv->SetFillColor(kWhite);
    cv->Divide(2,1,0.001,0.001);
    for (int axis=0;axis<2;++axis) {
        cv->cd(axis+1);
        gPad->SetMargin(.15,.04,.14,.11);
        gPad->SetTicks(1,1);
        TGraph observed,model;
        double top=0.;
        for (const auto& b:bins) {
            if (!b.n) continue;
            const double measured=std::sqrt((axis ? b.longitudinal : b.transverse)/b.n);
            const double expected=std::sqrt((axis ? b.expectedL : b.expectedT)/b.n);
            observed.AddPoint(b.drift/b.n,measured);
            model.AddPoint(b.drift/b.n,expected);
            top=std::max({top,measured,expected});
        }
        auto* frame=gPad->DrawFrame(0.,0.,1200.,top>0. ? 1.19*top : 1.);
        frame->GetXaxis()->SetTitle("Drift length (mm)");
        frame->GetYaxis()->SetTitle(axis ? "Longitudinal RMS (mm)" : "Transverse RMS per axis (mm)");
        for (auto* ax:{frame->GetXaxis(),frame->GetYaxis()}) {
            ax->SetTitleFont(132); ax->SetLabelFont(132);
            ax->SetTitleSize(.053); ax->SetLabelSize(.046); ax->SetTitleOffset(1.23);
        }
        TLatex title;
        title.SetTextFont(132); title.SetTextSize(.052); title.SetTextAlign(22);
        title.DrawLatexNDC(.55,.945,axis ? "(b) Longitudinal diffusion" : "(a) Transverse diffusion");
        model.SetLineColor(kBlue+1); model.SetLineWidth(2);
        model.SetMarkerColor(kBlue+1); model.SetMarkerStyle(24);
        auto* line=model.DrawClone(model.GetN()>1 ? "L SAME" : "P SAME");
        observed.SetMarkerStyle(20);
        auto* points=observed.DrawClone("P SAME");
        TLegend key(.18,.69,.68,.87);
        key.SetFillStyle(0); key.SetBorderSize(0); key.SetTextFont(132); key.SetTextSize(.044);
        key.AddEntry(points,source ? "Centroids scaled by #sqrt{N_{e}}" : "Single-hit residuals","p");
        key.AddEntry(line,"Diffusion model",model.GetN()>1 ? "l" : "p");
        key.DrawClone();
    }
    cv->Modified();
    cv->Update();
    return cv;
}
} // namespace pad_view::detail

void pad_view::Diffusion()
{
    try { if (!detail::s.file.empty()) detail::DrawDiffusion(); }
    catch (const std::exception& ex) { std::cerr<<ex.what()<<'\n'; }
}
