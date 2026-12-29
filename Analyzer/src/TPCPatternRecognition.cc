#include "../../include/LAMPSPadGeometry.hh"
#include "../include/TPCPatternRecognition.hh"
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

std::string TPCPatternRecognition::Methods() const
{
    std::string names;
    for (const auto& finder : finders_) {
        if (!names.empty()) names += "+";
        names += finder->Name();
    }
    return names;
}

void TPCPatternRecognition::Add(std::shared_ptr<const TPCPatternFinder> finder)
{
    if (!finder) throw std::invalid_argument("Null pattern finder");
    finders_.push_back(std::move(finder));
}

TPCPatternRecognition TPCPatternRecognition::Make(const std::string& mode)
{
    TPCPatternRecognition recognition;
    if (mode == "following" || mode == "hybrid")
        recognition.Add(std::make_shared<TPCTrackFollowing>());
    if (mode == "hough" || mode == "hybrid")
        recognition.Add(std::make_shared<TPCHoughTransform>());
    if (recognition.finders_.empty())
        throw std::invalid_argument("Choose following, hough or hybrid");
    return recognition;
}

std::vector<TPCHelixTrack> TPCPatternRecognition::Run(const std::vector<TPCHitCluster>& clusters) const
{
    if (finders_.empty() || options.minClusters < 3 || options.minClusters > lamps_pad::nLayers ||
        options.maxMissingLayers < 0 || options.maxMissingLayers >= lamps_pad::nLayers ||
        !(options.xyTolerance > 0.) || !(options.zTolerance > 0.) || !(options.maxSeedRms > 0.))
        throw std::invalid_argument("Invalid pattern recognition configuration");
    for (const auto& c : clusters)
        if (!lamps_pad::validLayer(c.layer)) throw std::invalid_argument("Invalid cluster layer");
    std::vector<TPCCandidate> pool;
    for (const auto& finder : finders_) finder->Propose(clusters, options, pool);
    return Select(clusters,options,std::move(pool));
}

std::vector<TPCHelixTrack> TPCPatternRecognition::Select(const std::vector<TPCHitCluster>& clusters,
                                                         const TPCPatternOptions& options,
                                                         std::vector<TPCCandidate> pool)
{
    // Normalize order and score all hypotheses before giving any finder ownership.
    std::set<std::vector<int>> seen;
    std::vector<TPCHelixTrack> ranked;
    for (auto& candidate : pool) {
        auto& ids = candidate.indices;
        if (static_cast<int>(ids.size()) < options.minClusters) continue;
        std::sort(ids.begin(),ids.end(),[&](int a, int b) {
            return clusters.at(a).layer < clusters.at(b).layer;
        });
        if (std::adjacent_find(ids.begin(),ids.end(),[&](int a, int b) {
                return clusters[a].layer == clusters[b].layer;
            }) != ids.end() || !seen.insert(ids).second) continue;
        TPCHelixTrack t;
        t.clusterIndices = std::move(ids);
        t.method = std::move(candidate.method);
        t.patternflag = TPCHelixTrack::PatternFlag(t.method);
        if (t.Initialize(clusters) && t.seedRms <= options.maxSeedRms)
            ranked.push_back(std::move(t));
    }
    auto score = [](const TPCHelixTrack& t) {
        return t.clusterIndices.size()/(1.+0.035*t.seedRms);
    };
    std::stable_sort(ranked.begin(), ranked.end(), [&](const auto& a, const auto& b) {
        return score(a) > score(b);
    });

    std::vector<bool> used(clusters.size());
    std::vector<TPCHelixTrack> tracks;
    for (auto& t : ranked) {
        auto& ids = t.clusterIndices;
        const auto size = ids.size();
        ids.erase(std::remove_if(ids.begin(),ids.end(),[&](int i) { return used[i]; }),ids.end());
        if (static_cast<int>(ids.size()) < options.minClusters || ids.size()*2 <= size) continue;
        if (ids.size() != size) {
            if (std::adjacent_find(ids.begin(),ids.end(),[&](int a, int b) {
                    return clusters[b].layer-clusters[a].layer > options.maxMissingLayers+1;
                }) != ids.end()) continue;
            if (!t.Initialize(clusters) || t.seedRms > options.maxSeedRms) continue;
        }
        for (int id : ids) used[id] = true;
        tracks.push_back(std::move(t));
    }
    return tracks;
}
