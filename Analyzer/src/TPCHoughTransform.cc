#include "../../include/LAMPSPadGeometry.hh"
#include "../include/TPCPatternRecognition.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <bitset>
#include <limits>
#include <stdexcept>
#include <utility>

namespace {
struct VotePoint {
    int index;
    double s; // transverse arc from the beam axis, mm
};
}

void TPCHoughTransform::Propose(const std::vector<TPCHitCluster>& hits,
                                const TPCPatternOptions& opt, std::vector<TPCCandidate>& pool) const
{
    if (static_cast<int>(hits.size()) < opt.minClusters) return;
    // For a circle through (0,0), sin(phi-alpha) = k*rho on the outgoing arc.
    // k is signed inverse diameter. Count distinct layers, not pad multiplicity.
    constexpr int angles = 720, halfBins = 200;
    constexpr double dk = 1./(210.*halfBins);
    const double turn = 2.*std::acos(-1.);
    const double da = turn/angles;
    struct Peak { int votes, k, a; };
    std::vector<Peak> peaks;
    std::vector<double> rho, phi;
    for (const auto& h : hits) {
        if (!lamps_pad::validLayer(h.layer)) throw std::invalid_argument("Invalid Hough layer");
        rho.push_back(std::hypot(h.x,h.y));
        phi.push_back(std::atan2(h.y,h.x));
    }
    for (int bin = -halfBins; bin <= halfBins; ++bin) {
        std::array<std::bitset<lamps_pad::nLayers>,angles> votes{};
        for (std::size_t i = 0; i < hits.size(); ++i) {
            const double u = bin*dk*rho[i];
            if (std::abs(u) >= 1.) continue;
            const double alpha = phi[i]-std::asin(u);
            const int a = (static_cast<int>(std::lround(alpha/da))+angles)%angles;
            for (int d = -1; d <= 1; ++d)
                votes[(a+d+angles)%angles].set(hits[i].layer);
        }
        for (int a = 0; a < angles; ++a) {
            const int n = static_cast<int>(votes[a].count());
            if (n >= opt.minClusters) peaks.push_back({n,bin,a});
        }
    }
    std::stable_sort(peaks.begin(),peaks.end(),[](Peak p, Peak q) { return p.votes > q.votes; });
    std::vector<Peak> selected;
    for (auto peak : peaks) {
        // Suppress close peaks across the azimuth wrap as well.
        if (std::any_of(selected.begin(),selected.end(),[&](Peak p) {
                int diff = std::abs(peak.a-p.a);
                return std::min(diff,angles-diff) <= 3 && std::abs(p.k-peak.k) <= 4;
            })) continue;
        selected.push_back(peak);
        if (selected.size() >= 96) break;
    }

    for (auto peak : selected) {
        const double k = peak.k*dk, alpha = peak.a*da;
        std::vector<VotePoint> road;
        std::vector<double> residual(hits.size());
        for (std::size_t i = 0; i < hits.size(); ++i) {
            const double u = k*rho[i];
            if (std::abs(u) >= 1. || std::cos(phi[i]-alpha) <= 0.) continue;
            residual[i] = rho[i]*(std::sin(phi[i]-alpha)-u);
            if (std::abs(residual[i]) <= opt.xyTolerance)
                road.push_back({static_cast<int>(i),k == 0. ? rho[i] : std::asin(u)/k});
        }

        // Resolve the longitudinal ambiguity using separated pairs in (s,z).
        // Remove one winning line at a time so overlapping XY roads can split in Z.
        while (static_cast<int>(road.size()) >= opt.minClusters) {
            std::vector<int> best;
            double bestCost = std::numeric_limits<double>::infinity();
            for (const auto& p : road) for (const auto& q : road) {
                if (hits[q.index].layer-hits[p.index].layer < std::min(3,opt.minClusters-1) || q.s-p.s < 15.) continue;
                const double slope = (hits[q.index].z-hits[p.index].z)/(q.s-p.s);
                std::array<int,lamps_pad::nLayers> chosen;
                chosen.fill(-1);
                std::array<double,lamps_pad::nLayers> cost{};
                for (const auto& point : road) {
                    const int i = point.index, layer = hits[i].layer;
                    const double dz = hits[i].z-hits[p.index].z-slope*(point.s-p.s);
                    const double du = residual[i]/opt.xyTolerance;
                    const double dv = dz/(opt.zTolerance + 2.*std::abs(slope));
                    const double score = du*du+dv*dv;
                    if (score <= 1. && (chosen[layer] < 0 || score < cost[layer])) {
                        chosen[layer] = i;
                        cost[layer] = score;
                    }
                }
                std::vector<int> run;
                double total = 0.;
                for (int l = 0; l < lamps_pad::nLayers; ++l) {
                    if (chosen[l] < 0) continue;
                    if (!run.empty() && l-hits[run.back()].layer > opt.maxMissingLayers+1) {
                        run.clear();
                        total = 0.;
                    }
                    run.push_back(chosen[l]);
                    total += cost[l];
                    if (run.size() > best.size() || (run.size() == best.size() && total < bestCost)) {
                        best = run;
                        bestCost = total;
                    }
                }
            }
            if (static_cast<int>(best.size()) < opt.minClusters) break;
            road.erase(std::remove_if(road.begin(),road.end(),[&](VotePoint p) {
                return std::find(best.begin(),best.end(),p.index) != best.end();
            }),road.end());
            pool.push_back({std::move(best),Name()});
        }
    }
}
