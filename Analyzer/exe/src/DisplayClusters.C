/// @file
/// @brief Recluster pad hits from a simulation or tracking file in an interactive event view.
/// Select a cluster to inspect its members, neighboring pads and Z separations under trial cuts.

#include "../../include/LoadAnalyzer.hh"
#include <filesystem>
#include <iostream>

void DisplayClusters(const char* file=nullptr, Long64_t entry=0, int cluster=-1,
                     double maxZSpan=15., bool crossSectors=true,
                     const char* source="auto", const char* output="")
{
    try {
        if (!file) {
            file = std::filesystem::exists("Out/pions.root") ? "Out/pions.root" : "build/Out/pions.root";
        }
        auto* canvas = pad_view::Open(file,entry,cluster,maxZSpan,crossSectors,source);
        if (output && *output) canvas->SaveAs(output);
    } catch (const std::exception& ex) {
        std::cerr << "DisplayClusters: " << ex.what() << std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
