#pragma once
#include "TPCHit.hh"
#include <vector>

/// Groups pad hits on one layer and stores their indices, energy-weighted
/// centroid, total energy and nominal position uncertainties.
struct TPCHitCluster {
    int layer = -1;
    int sectorMask = 0; // bit (sector-1), including all sectors at a boundary
    double x = 0., y = 0., z = 0., edep = 0.;
    double sigmaX = 0., sigmaY = 0., sigmaZ = 0.; // nominal uncertainties in mm
    double covXY = 0.; // mm^2
    std::vector<int> hitIndices;

    void ComputeMoments(const std::vector<TPCHit>& hits, double padSigmaZ);
};
