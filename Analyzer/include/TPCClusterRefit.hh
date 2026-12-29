#pragma once
#include "TPCHitPropagator.hh"

/// Controls rejection of clusters whose normalized residual exceeds the pull limit.
struct TPCClusterRemoval {
    bool enabled=true;
    double maxPull=4.;
};

/// Removes outliers, then optionally assigns free clusters to competing tracks.
/// Retains the last valid fit when a proposed change fails.
struct TPCClusterRefit {
    TPCHitPropagator propagation;
    TPCFitOptions fit;
    TPCClusterRemoval removal;
    bool assign=false;
    int minClusters=TPCPatternOptions{}.minClusters;
    /// Counts proposed, accepted and failed changes during one recovery pass.
    struct Stats {
        int proposals=0, contested=0, attempts=0, failed=0, added=0;
        int removed=0, removalFailed=0;
    };
    std::string Description() const;
    std::string Metadata() const;
    Stats Run(const std::vector<TPCHitCluster>& clusters,
              std::vector<TPCHelixTrack>& tracks) const;
};
