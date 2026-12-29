#pragma once
#include "TPCPatternRecognition.hh"

/// Searches unassigned clusters for additional tracks using a Hough transform
/// that allows circles displaced from the beam axis.
class TPCSecondarySearch {
public:
    bool enabled = true;
    void Run(const std::vector<TPCHitCluster>& clusters, std::vector<TPCHelixTrack>& tracks,
             const TPCPatternOptions& options) const;
};
