#pragma once
#include "TPCHitCluster.hh"
#include <utility>

/// Links samples on the same or adjacent pads within a layer, optionally across sectors.
/// The Z cut applies to each link, so a connected cluster can span a larger distance.
class TPCHitClustering {
public:
    double maxZSpan = 15.; // Inclusive |dz| per link on the same or adjacent pads (mm).
    double padSigmaZ = 1.; // nominal single-pad uncertainty in mm
    bool crossSectors = true;
    // Signed distance along a layer, including missing columns and sector wrap.
    static int ColumnOffset(const TPCHit& origin, const TPCHit& hit);
    using Link = std::pair<int,int>; // Hit indices for a link joining two components.
    std::vector<TPCHitCluster> Run(const std::vector<TPCHit>& hits,
                                   std::vector<Link>* links=nullptr) const;
};
