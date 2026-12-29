#include "../../include/LAMPSPadGeometry.hh"
#include "../include/TPCPatternRecognition.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

void TPCTrackFollowing::Propose(const std::vector<TPCHitCluster>& hits,
                                const TPCPatternOptions& opt, std::vector<TPCCandidate>& pool) const
{
    std::array<std::vector<int>,lamps_pad::nLayers> layers;
    std::vector<double> radius, phi;
    for (int i = 0; i < static_cast<int>(hits.size()); ++i) {
        const auto& h = hits[i];
        layers.at(h.layer).push_back(i);
        radius.push_back(std::hypot(h.x, h.y));
        phi.push_back(std::atan2(h.y,h.x));
    }
    const double turn = 2.*std::acos(-1.);
    const int maxStep = opt.maxMissingLayers+1;
    // Start outside and try the least crowded seeds first within each ring.
    std::vector<int> neighbors(hits.size());
    for (int outer = lamps_pad::nLayers-1; outer >= opt.minClusters-1; --outer) {
        auto& seeds = layers[outer];
        for (int i : seeds) for (int j : seeds) {
            if (std::abs(hits[i].z-hits[j].z) < 2*opt.zTolerance &&
                std::hypot(hits[i].x-hits[j].x,hits[i].y-hits[j].y) < 3*opt.xyTolerance)
                ++neighbors[i];
        }
        std::stable_sort(seeds.begin(), seeds.end(), [&](int a, int b) {
            return neighbors[a] < neighbors[b];
        });
        for (int first : seeds) {
            for (int second = outer-1; second >= std::max(0,outer-maxStep); --second) {
                for (int next : layers[second]) {
                    const int gap = outer-second;
                    if (radius[first]-radius[next] < 2. ||
                        std::hypot(hits[first].x-hits[next].x,hits[first].y-hits[next].y) > 27.*gap ||
                        std::abs(hits[first].z-hits[next].z) > 75.*gap) continue;
                    std::vector<int> path{first,next};
                    for (int layer = second-1; layer >= 0; --layer) {
                        const int a = path.back();
                        const int b = path[path.size()-std::min<std::size_t>(4,path.size())];
                        const int step = hits[a].layer-layer;
                        if (step > maxStep) break;
                        // Local slopes in cylindrical coordinates, independent of the beam position.
                        const double dr = radius[b]-radius[a];
                        const double dphi = std::remainder(phi[b]-phi[a],turn)/dr;
                        const double dz = (hits[b].z-hits[a].z)/dr;
                        int best = -1;
                        double bestScore = 1.;
                        for (int i : layers[layer]) {
                            const double delta = radius[i]-radius[a];
                            if (delta > -1.) continue;
                            const double transverse = radius[i]*std::remainder(phi[i]-phi[a]-dphi*delta,turn);
                            const double longitudinal = hits[i].z-hits[a].z-dz*delta;
                            const double scale = (1.+0.25*(step-1))*(path.size()==2 ? 1.3 : 1.);
                            const double score = std::hypot(transverse/opt.xyTolerance,
                                longitudinal/(opt.zTolerance+2.*std::abs(dz)))/scale;
                            if (score < bestScore) {
                                bestScore = score;
                                best = i;
                            }
                        }
                        if (best >= 0) path.push_back(best);
                    }
                    if (static_cast<int>(path.size()) >= opt.minClusters)
                        pool.push_back({std::move(path),Name()});
                }
            }
        }
    }
}
