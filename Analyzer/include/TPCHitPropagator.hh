#pragma once
#include "TPCHelixTrack.hh"
#include "TPCPatternRecognition.hh"

/// Extrapolates a helix in a uniform axial field and finds compatible clusters.
/// Signed 3D path length starts at the first fitted projection and follows the fit order.
class TPCHitPropagator {
public:
    /// Predicted position and tangent where the helix crosses a cylinder about the beam axis.
    struct Crossing {
        double path;
        TVector3 position, direction;
    };
    /// A cluster near a predicted crossing, its current assignment and its residual score.
    struct Match {
        int cluster, assignedTrack; // -1 means an unassigned cluster
        Crossing prediction;
        double residualXY, residualZ, score; // unsigned XY, measured minus predicted Z
    };

    double extension = 400.; // beyond each end of the measured arc
    double xyTolerance = TPCPatternOptions{}.xyTolerance;
    double zTolerance = TPCPatternOptions{}.zTolerance;

    // All isolated crossings of a cylinder about the beam axis, ordered by path.
    std::vector<Crossing> Crossings(const TPCHelixTrack& track, double radius) const;

    // Keep all alternatives. No truth, reassignment or refitting.
    std::vector<Match> Find(const TPCHelixTrack& track, int trackIndex,
                            const std::vector<TPCHitCluster>& clusters,
                            const std::vector<int>& clusterTrack,
                            bool includeAssigned = false) const;
};
