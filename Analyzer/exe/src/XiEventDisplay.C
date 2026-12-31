/// @file
/// @brief Open a Xi reconstruction file and its associated tracks to inspect cascade decays.
/// Compare reconstructed vertices and particle assignments with available MC truth.

// From build/: root -l 'Analyzer/exe/src/XiEventDisplay.C("Out/xi_tracked_xi.root",0)'
#include "../../include/LoadAnalyzer.hh"
#include "../../src/XiView.cc"

void XiEventDisplay(const char* input="Out/xi_tracked_xi.root",Long64_t entry=0,
               const char* output="",const char* tracked="")
{
    try {
        xi_view::State next;
        next.input=xi_view::Open(input,tracked);
        next.Load(entry);
        xi_view::view=std::move(next);
        xi_view::Draw();
        if (output && *output) {
            const auto dir=std::filesystem::path(output).parent_path();
            if (!dir.empty()) std::filesystem::create_directories(dir);
            xi_view::Canvas()->SaveAs(output);
        }
    } catch (const std::exception& ex) {
        std::cerr<<"XiEventDisplay: "<<ex.what()<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
