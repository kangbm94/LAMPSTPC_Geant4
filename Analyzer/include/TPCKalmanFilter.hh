#pragma once
#include "TPCGeometryManager.hh"
#include "TPCHelixTrack.hh"

/// Propagates an extended Kalman filter backward through the TPC gas to estimate
/// momentum at the first measurement while preserving the original helix fit.
class TPCKalmanFilter {
public:
    bool enabled = false;
    double bz = 1.;         // tesla
    double massGeV = 0.;    // 0 selects the closer pion/proton dE/dx band
    TPCGeometryManager geometry;

    bool Valid() const
    {
        return !enabled || (std::isfinite(bz) && bz!=0. && std::isfinite(massGeV) && massGeV>=0.);
    }
    std::string Metadata() const;
    static TPCKalmanFilter FromMetadata(const std::string& settings);
    void Run(const std::vector<TPCHitCluster>& clusters, std::vector<TPCHelixTrack>& tracks,
             const TPCFitOptions& fit) const;
    TPCKalmanResult Filter(const std::vector<TPCHitCluster>& clusters,
                           const TPCHelixTrack& track, const TPCFitOptions& fit) const;
};
