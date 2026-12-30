#pragma once
#include "TPCHitClustering.hh"
#include <limits>

/// Reclusters an event under trial cuts and tracks the selected pad through splits and merges.
class TPCClusterStudy {
public:
    TPCHitClustering policy;
    std::vector<TPCHit> hits;
    std::vector<TPCHitCluster> clusters;
    std::vector<int> owner, nearby;
    std::vector<TPCHitClustering::Link> links;
    int selected = -1, anchor = -1, seed = -1;

    /// Z span and the closest hit pair across neighboring clusters on the same layer.
    struct Diagnostic {
        double span = 0.;
        double gap = std::numeric_limits<double>::infinity();
        int neighbor = -1, memberHit = -1, otherHit = -1;
    };
    std::vector<Diagnostic> diagnostics; // Indexed by cluster ID.
    // Optional pad-to-track links are used only after reconstruction.
    std::vector<std::vector<int>> padTracks;
    /// Clusters on one layer that contain contributions from the same simulated track.
    struct Repeat {
        int track, layer;
        std::vector<int> ids;
    };
    std::vector<Repeat> repeats;
    std::vector<bool> repeated; // Indexed by current cluster ID.
    /// One point per physical pad, with signed sector-local offset in mm.
    struct PadShare { double dx, fraction; };
    struct ChargeDistribution {
        bool usesElectrons;
        std::vector<PadShare> pads;
        bool IsShared() const { return pads.size() >= 2; }
    };
    static ChargeDistribution ChargeShares(const TPCHitCluster& cluster,
                                            const std::vector<TPCHit>& hits);
    void Recluster();
    void Select(int id);
    /// Number of hits in the anchor cluster and total clusters in the event for a trial cut.
    struct Counts { int members, clusters; };
    Counts CountsAt(double span) const;
    int Offset(int i) const { return TPCHitClustering::ColumnOffset(hits.at(seed),hits.at(i)); }
    double DeltaZ(int i) const { return hits.at(i).z-hits.at(seed).z; }
    bool Member(int i) const { return owner.at(i)==selected; }
};
