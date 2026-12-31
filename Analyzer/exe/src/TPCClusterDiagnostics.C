/// @file
/// @brief Recluster pad hits from a simulation or tracking file in an interactive event view.
/// Select a cluster to inspect its members, neighboring pads and Z separations under trial cuts.

#include "../../include/LoadAnalyzer.hh"
#include "../../include/ClusterView.hh"
#include <filesystem>
#include <iostream>

void TPCClusterDiagnostics(const char* file=nullptr, Long64_t entry=0, int cluster=-1,
                     double maxZSpan=15., bool crossSectors=true,
                     const char* source="auto", const char* output="")
{
    try {
        if (!file) {
            file = std::filesystem::exists("Out/pions.root") ? "Out/pions.root" : "build/Out/pions.root";
        }
        auto* canvas = pad_view::Open(file,entry,cluster,maxZSpan,crossSectors,source);
        if (output && *output) {
            canvas->SaveAs(output);
            const std::filesystem::path path(output);
            const auto charge=path.parent_path()/(path.stem().string()+"_charge"+path.extension().string());
            pad_view::detail::DrawCharge(true)->SaveAs(charge.string().c_str());
            const auto drift=(path.parent_path()/(path.stem().string()+"_drift")).string();
            pad_view::detail::DrawDrift(true)->SaveAs((drift+path.extension().string()).c_str());
            pad_view::detail::s.drift->SaveTable(drift+".csv");
            const auto stem=(path.parent_path()/(path.stem().string()+"_diffusion")).string();
            if (auto* cv=pad_view::detail::DrawDiffusion(stem+".csv"))
                cv->SaveAs((stem+path.extension().string()).c_str());
        }
    } catch (const std::exception& ex) {
        std::cerr << "TPCClusterDiagnostics: " << ex.what() << std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
