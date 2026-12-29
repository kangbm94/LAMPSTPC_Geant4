#include "GenfitManager.hh"
#include "TPCEventIO.hh"
#include <TFile.h>
#include <iostream>

bool Probe(GenfitManager& manager, const TPCEvent& event, TPCHelixTrack seed)
{
    auto& ids = seed.clusterIndices;
    if (!seed.fitted || ids.size() < 7) return false;
    const auto mid = ids.size() / 2;
    const int id = ids[mid];
    ids.erase(ids.begin() + mid);
    auto track = manager.MakeTrack(seed, event.clusters);
    if (!track.Fit()) return false;
    auto hit = manager.MakeHit(event.clusters.at(id), id, seed);
    auto near = track.ExtrapolateToPoint(hit.Position());
    auto ahead = track.ExtrapolateBy(20., -1);
    track.InsertHit(mid, hit);
    if (!track.Fit()) return false;
    auto first = track.ExtrapolateBy(0.);
    std::cout << "Event " << event.eventID << ", cluster " << id
              << ", distance (mm) " << (near.position-hit.Position()).Mag()
              << ", z 20 mm past last hit (mm) " << ahead.position.Z()
              << ", refit p (GeV/c) " << first.momentum.Mag() << '\n';
    return true;
}

int main(int argc, char** argv) try {
    if (argc != 3) {
        std::cerr << "Usage: GenfitExample geometry.root events.root\n";
        return 1;
    }
    GenfitManager manager;
    manager.Initialize(argv[1], 1.0, "cluster");  // 1 T, charged pion
    TFile input(argv[2], "READ");
    auto* tree = input.Get<TTree>("tree");
    if (!tree) return 2;
    tpc_io::PadReader reader(tree, tpc_io::PadPrefix(*tree, "auto"));
    TPCAnalysisManager tracker("hybrid");
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
        auto event = reader.Read(i);
        tracker.Process(event);
        for (const auto& seed : event.tracks)
            if (Probe(manager, event, seed)) return 0;
    }
    std::cerr << "No usable track\n";
    return 3;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 4;
}
