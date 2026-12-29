#include "../include/TPCHitCluster.hh"
#include "../../include/LAMPSPadGeometry.hh"
#include <cmath>
#include <stdexcept>

void TPCHitCluster::ComputeMoments(const std::vector<TPCHit>& hits, double padSigmaZ)
{
    using namespace lamps_pad;
    if (hitIndices.empty()) throw std::invalid_argument("Empty TPC cluster");
    layer = hits.at(hitIndices.front()).layer;
    x = y = z = edep = covXY = 0.;
    sectorMask = 0;
    // Independent uniform pad errors in local transverse and radial directions.
    // Rotate each covariance before adding it, also at a sector boundary.
    constexpr double vu = pitch*pitch/12., vv = step*step/12.;
    double vx = 0., vy = 0., sumW2 = 0.;
    for (int i : hitIndices) {
        const auto& hit = hits.at(i);
        if (!hit.IsValid() || hit.layer != layer) throw std::invalid_argument("Invalid cluster member");
        sectorMask |= 1 << (hit.sector-1);
        const auto v = axis[hit.sector-1];
        const double w = hit.edep;
        edep += w;
        x += w*hit.x;
        y += w*hit.y;
        z += w*hit.z;
        sumW2 += w*w;
        vx += w*w*(vu*v.y*v.y + vv*v.x*v.x);
        vy += w*w*(vu*v.x*v.x + vv*v.y*v.y);
        covXY += w*w*(vv-vu)*v.x*v.y;
    }
    x /= edep;
    y /= edep;
    z /= edep;
    sigmaX = std::sqrt(vx)/edep;
    sigmaY = std::sqrt(vy)/edep;
    sigmaZ = padSigmaZ*std::sqrt(sumW2)/edep;
    covXY /= edep*edep;
}
