/// @file
/// @brief Browse saved tracks, clusters and detector hits in a TPCTracking file.
/// Filter events by ownership or a ROOT expression and optionally save a snapshot.

// From build/: root -l 'Analyzer/exe/src/DisplayTPC.C("Out/pions_tracked.root",0,0)'
#include "../../include/LoadAnalyzer.hh"
#include <filesystem>
#include <iostream>

void DisplayTPC(const char* tracked=nullptr,Long64_t entry=0,int track=0,
                const char* output="",const char* geant4="",const std::string& condition="")
{
    if (!tracked) {
        tracked = std::filesystem::exists("Out/pions_tracked.root") ?
                  "Out/pions_tracked.root" : "build/Out/pions_tracked.root";
    }
    // Check the request before replacing a working interactive display.
    std::string error;
    tpc_view::Selection selection;
    {
        TDirectory::TContext context;
        TFile file(tracked,"READ");
        auto* tree=file.Get<TTree>("tree");
        if (!tree || !tree->GetBranch("helix_cx") || !file.Get<TNamed>("tracking"))
            error="Expected a TPCTracking output file";
        else if (entry<0 || entry>=tree->GetEntries())
            error="Event entry outside the tracked file";
        else if (track<0) error="Track indices start at zero";
        else if (!condition.empty() && condition!="all") {
            error=selection.Scan(*tree,condition,entry);
            if (error.empty() && selection.Active()) {
                const auto& first=selection.Current();
                entry=first.entry;
                track=first.FirstTrack();
            }
        }
        else if (track>0) {
            TTreeReader reader(tree);
            TTreeReaderValue<std::vector<int>> counts(reader,"trackNClusters");
            if (reader.SetEntry(entry)!=TTreeReader::kEntryValid || size_t(track)>=counts->size())
                error="Track index outside this event";
        }
    }
    if (!error.empty()) {
        std::cerr << "DisplayTPC: " << error << " (" << tracked << ")\n";
        if (gROOT->IsBatch()) gSystem->Exit(1);
        return;
    }
    try {
        tpc_view::Show(tracked,entry,track,geant4,std::move(selection));
        if (output && *output) tpc_view::Canvas()->SaveAs(output);
    } catch (const std::exception& ex) {
        std::cerr << "DisplayTPC: " << ex.what() << std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}

// Start on the first matching track at or after the requested entry.
void DisplayTPC(const char* tracked,const std::string& condition,Long64_t start=0,const char* output="")
{
    DisplayTPC(tracked,start,0,output,"",condition);
}
