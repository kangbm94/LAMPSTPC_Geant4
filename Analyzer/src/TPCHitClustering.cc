#include "../include/TPCHitClustering.hh"
#include "../../include/LAMPSPadGeometry.hh"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>

bool TPCHit::IsValid() const
{
    return lamps_pad::validAddress(sector,layer,row) && electrons >= -1 &&
           std::isfinite(x) && std::isfinite(y) && std::isfinite(z) &&
           std::isfinite(edep) && edep > 0.;
}

namespace {
// Local positive rows point toward the next sector. Include uninstrumented
// columns in the circular numbering so a walk stops at the outer-layer gaps.
int PadColumn(const TPCHit& h)
{
    using namespace lamps_pad;
    const int gap = skip(h.layer);
    const int width = columnsPerSector(h.layer);
    const int local = h.row > 0 ? h.row+gap-1 : h.row-gap;
    return (h.sector-1)*width + width/2 + local;
}
}

int TPCHitClustering::ColumnOffset(const TPCHit& origin, const TPCHit& hit)
{
    if (origin.layer != hit.layer || !origin.IsValid() || !hit.IsValid())
        throw std::invalid_argument("Column offsets require valid hits on one layer");
    const int layer = origin.layer;
    const int ring = lamps_pad::columnsPerRing(layer);
    return (PadColumn(hit)-PadColumn(origin)+ring+ring/2)%ring-ring/2;
}

std::vector<TPCHitCluster> TPCHitClustering::Run(const std::vector<TPCHit>& hits,
                                                   std::vector<Link>* links) const
{
    if (!std::isfinite(maxZSpan) || maxZSpan < 0. || !std::isfinite(padSigmaZ) || padSigmaZ <= 0.)
        throw std::invalid_argument("Invalid pad hit Z cut or resolution");
    std::vector<int> order(hits.size());
    std::iota(order.begin(), order.end(), 0);
    for (const auto& h : hits)
        if (!h.IsValid()) throw std::invalid_argument("Invalid TPC pad address, position or energy");
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return hits[a].z < hits[b].z; });
    // In increasing Z, only the most recent hit on each candidate pad is
    // needed. Any older hit in range already links to it on that same pad.
    if (links) links->clear();
    std::map<std::pair<int,int>,int> latest;
    std::vector<int> parent(hits.size()),size(hits.size(),1);
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int i) {
        while (parent[i]!=i) {
            parent[i]=parent[parent[i]];
            i=parent[i];
        }
        return i;
    };
    for (int i:order) {
        const auto& h=hits[i];
        const int col=PadColumn(h);
        const int width=lamps_pad::columnsPerSector(h.layer);
        const int ring=lamps_pad::columnsPerRing(h.layer);
        for (int offset:{0,-1,1}) {
            const int next=(col+offset+ring)%ring;
            if (!crossSectors && next/width!=col/width) continue;
            const auto it=latest.find({h.layer,next});
            if (it==latest.end()) continue;
            const int j=it->second;
            if (h.z-hits[j].z>maxZSpan) continue;
            int a=root(i),b=root(j);
            if (a==b) continue;
            if (size[a]<size[b]) std::swap(a,b);
            parent[b]=a;
            size[a]+=size[b];
            if (links) links->emplace_back(j,i);
        }
        latest[{h.layer,col}]=i;
    }

    // Keep the lowest-Z member first for the inspector's reference point.
    std::vector<TPCHitCluster> result;
    std::vector<int> group(hits.size(),-1);
    for (int i:order) {
        int& id=group[root(i)];
        if (id<0) {
            id=static_cast<int>(result.size());
            result.emplace_back();
        }
        result[id].hitIndices.push_back(i);
    }
    for (auto& cluster:result) cluster.ComputeMoments(hits,padSigmaZ);
    return result;
}
