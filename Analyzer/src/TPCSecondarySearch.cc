#include "../include/TPCSecondarySearch.hh"
#include <algorithm>
#include <cmath>
#include <iterator>

namespace {
struct ChordPoint {
    int index, layer;
    double x, y, z;
};

// A and B are trial endpoints on different layers. Their midpoint is the
// local origin and they lie at (-d,0) and (d,0). All circle centers lie on
// the local y axis. Bin the signed sagitta instead of an unbounded radius.
void VoteOnChord(const std::vector<TPCHitCluster>& clusters, const std::vector<int>& free,
                 size_t first, size_t last, const TPCPatternOptions& opt,
                 std::vector<TPCCandidate>& pool)
{
    const auto& a = clusters[free[first]];
    const auto& b = clusters[free[last]];
    const double dx = b.x-a.x, dy = b.y-a.y;
    const double length = std::hypot(dx,dy);
    if (length < 1.e-6) return;
    const double d = length/2.;
    const double dz = b.z-a.z;
    const int maxStep = opt.maxMissingLayers+1;
    const double zMargin = opt.zTolerance + 2.*std::abs(dz)/length;
    std::vector<ChordPoint> points;
    int layers = 2, previous = a.layer;
    for (size_t j=first+1; j<last; ++j) {
        const int index = free[j];
        const auto& p = clusters[index];
        if (p.layer==a.layer || p.layer==b.layer) continue;
        if (p.layer-previous > maxStep) return;
        if (p.z<std::min(a.z,b.z)-zMargin || p.z>std::max(a.z,b.z)+zMargin) continue;
        const double x = ((p.x-a.x)*dx + (p.y-a.y)*dy)/length - d;
        const double y = ((p.y-a.y)*dx - (p.x-a.x)*dy)/length;
        // An intermediate point on the minor arc lies inside the diameter disk.
        if (x*x+y*y > (d+opt.xyTolerance)*(d+opt.xyTolerance)) continue;
        if (p.layer!=previous) ++layers;
        previous = p.layer;
        points.push_back({index,p.layer,x,y,p.z});
    }
    if (layers<opt.minClusters || b.layer-previous>maxStep) return;

    // For sagitta h, the half opening angle is beta=2 atan(h/d).
    // The center is (0,-d cot(beta)), with radius d/|sin(beta)|.
    // Evaluate one accumulator bin at a time, counting each layer just once.
    const int steps = std::max(1,int(std::ceil(d/opt.xyTolerance)));
    std::vector<int> best, votes;
    double bestCost = 0.;
    for (int bin=-steps; bin<=steps; ++bin) {
        const double beta = 2.*std::atan(double(bin)/steps);
        const double sinB = std::sin(beta), cosB = std::cos(beta);
        const double span = bin==0 ? length : length*beta/sinB;
        const double zCut = opt.zTolerance + 2.*std::abs(dz)/span;
        votes.clear();
        votes.push_back(free[first]);
        double total = 0., layerCost = 0.;
        for (const auto& p : points) {
            const int gap = p.layer-clusters[votes.back()].layer;
            if (gap>maxStep) break;
            // Scale by sin(beta) to keep the straight-line limit finite.
            const double u = p.x*sinB, v = d*cosB+p.y*sinB;
            const double radial = bin==0 ? p.y : (std::hypot(u,v)-d)/sinB;
            if (std::abs(radial)>opt.xyTolerance) continue;
            const double fraction = bin==0 ? (p.x+d)/length : .5*(1.+std::atan2(u,v)/beta);
            if (fraction<0. || fraction>1.) continue;
            const double du = radial/opt.xyTolerance;
            const double dv = (p.z-a.z-dz*fraction)/zCut;
            const double cost = du*du+dv*dv;
            if (cost>1.) continue;
            if (gap==0) {
                if (cost>=layerCost) continue;
                total -= layerCost;
                votes.back() = p.index;
            } else {
                votes.push_back(p.index);
            }
            layerCost = cost;
            total += cost;
        }
        if (b.layer-clusters[votes.back()].layer>maxStep) continue;
        votes.push_back(free[last]);
        if (votes.size()>best.size() || (votes.size()==best.size() && total<bestCost)) {
            best = votes;
            bestCost = total;
        }
    }
    if (int(best.size())>=opt.minClusters)
        pool.push_back({std::move(best),"secondaryHough"});
}
}

void TPCSecondarySearch::Run(const std::vector<TPCHitCluster>& clusters,
                             std::vector<TPCHelixTrack>& tracks,
                             const TPCPatternOptions& options) const
{
    if (!enabled) return;
    std::vector<bool> claimed(clusters.size());
    for (const auto& track : tracks)
        for (int index : track.clusterIndices) claimed.at(index) = true;

    // Keep event indices so the seed, fit and truth association use the same links.
    std::vector<int> remaining;
    for (size_t i=0; i<clusters.size(); ++i)
        if (!claimed[i]) remaining.push_back(i);
    if (int(remaining.size())<options.minClusters) return;
    std::stable_sort(remaining.begin(),remaining.end(),[&](int i, int j) {
        return clusters[i].layer<clusters[j].layer;
    });

    std::vector<TPCCandidate> pool;
    for (size_t first=0; first<remaining.size(); ++first) {
        const int startLayer = clusters[remaining[first]].layer;
        for (size_t last=first+options.minClusters-1; last<remaining.size(); ++last) {
            if (clusters[remaining[last]].layer-startLayer+1<options.minClusters) continue;
            VoteOnChord(clusters,remaining,first,last,options,pool);
        }
    }
    if (pool.empty()) return;
    auto extra = TPCPatternRecognition::Select(clusters,options,std::move(pool));
    tracks.insert(tracks.end(),std::make_move_iterator(extra.begin()),std::make_move_iterator(extra.end()));
}
