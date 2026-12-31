/// @file
/// @brief Display raw hits, pad hits and clusters from Geant4 with and without smearing.
/// Select a Geant4 track ID for the local view or use zero for automatic selection.

#include "../../include/LoadAnalyzer.hh"

// Reset the selection when opening a new file. Navigation stays in the current view.
void TPCHitSmearingDiagnostics(const char* file, Long64_t entry, int trackID, const char* output="")
{
    lamps_display::viewMode = 0;
    lamps_display::filename = file;
    auto* canvas = lamps_display::Show(entry,trackID);
    if (!canvas) {
        if (gROOT->IsBatch()) gSystem->Exit(1);
        return;
    }
    if (output && *output) {
        canvas->SaveAs(output);
        const std::filesystem::path path(output);
        const auto residuals=path.parent_path()/(path.stem().string()+"_residuals"+path.extension().string());
        if (auto* cv=lamps_display::ResidualCanvas()) cv->SaveAs(residuals.string().c_str());
    }
}

// Keep the three-argument form for callers that let the display choose the track.
void TPCHitSmearingDiagnostics(const char* file="Out/pions.root", Long64_t entry=0, const char* output="")
{
    TPCHitSmearingDiagnostics(file,entry,0,output);
}
