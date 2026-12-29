/// @file
/// @brief Compare electron cloud centroids with their original Geant4 steps in electron mode.
/// Write a CSV of measured and expected single-electron widths versus drift distance.

#include "../../include/AnalyzerOutput.hh"
#include "TFile.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TROOT.h"
#include "TSystem.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

namespace tpc_diffusion {
struct Bin {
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

std::string Run(const char* name)
{
    TDirectory::TContext context;
    TFile input(name,"READ");
    auto* t=input.Get<TTree>("tree");
    if (!t || !t->GetBranch("SmearedTPCrawSourceIndex")) return "Expected electron-mode Geant4 file";
    TTreeReader r(t);
    using D=TTreeReaderValue<std::vector<double>>;
    using I=TTreeReaderValue<std::vector<int>>;
    D x(r,"TPCrawX"),y(r,"TPCrawY"),z(r,"TPCrawZ"),sx(r,"SmearedTPCrawX"),
      sy(r,"SmearedTPCrawY"),sz(r,"SmearedTPCrawZ");
    I source(r,"SmearedTPCrawSourceIndex"),electrons(r,"SmearedTPCrawNElectrons");
    TTreeReaderValue<double> readout(r,"TPCReadoutZ"),dt(r,"TPCDiffusionT"),dl(r,"TPCDiffusionL");
    Bin bins[12];
    long long clouds=0;
    for (Long64_t e=0;e<t->GetEntries();++e) {
        if (r.SetEntry(e)!=TTreeReader::kEntryValid || source->size()!=sx->size() ||
            electrons->size()!=sx->size()) return "Inconsistent electron-mode input";
        for (size_t i=0;i<source->size();++i) {
            const int j=source->at(i);
            if (j<0 || size_t(j)>=z->size() || electrons->at(i)<1) return "Invalid electron cloud";
            const double d=std::abs(z->at(j)-*readout);
            if (!(d<1200.)) continue;
            bins[int(d/100.)].Add(electrons->at(i),d,sx->at(i)-x->at(j),sy->at(i)-y->at(j),
                                  sz->at(i)-z->at(j),*dt,*dl);
            ++clouds;
        }
    }
    if (!clouds) return "No electron clouds in the drift range";
    std::ostringstream csv;
    csv<<"driftLowMM,driftHighMM,clouds,meanDriftMM,rmsTMM,expectedTMM,rmsLMM,expectedLMM\n";
    for (int i=0;i<12;++i) {
        const auto& b=bins[i];
        if (b.n) csv<<100*i<<','<<100*(i+1)<<','<<b.n<<','<<b.drift/b.n<<','
                    <<std::sqrt(b.transverse/b.n)<<','<<std::sqrt(b.expectedT/b.n)<<','
                    <<std::sqrt(b.longitudinal/b.n)<<','<<std::sqrt(b.expectedL/b.n)<<'\n';
    }
    std::filesystem::create_directories(analyzer::figures);
    const auto path=analyzer::figures.string()+"/"+std::filesystem::path(name).stem().string()+"_diffusion.csv";
    if (!(std::ofstream(path)<<csv.str())) return "Cannot save diffusion table";
    std::cout<<clouds<<" clouds in "<<t->GetEntries()<<" events\n"<<csv.str();
    return {};
}
}
void CheckTPCDiffusion(const char* input)
{
    const auto error=tpc_diffusion::Run(input);
    if (!error.empty()) {
        std::cerr<<"CheckTPCDiffusion: "<<error<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
