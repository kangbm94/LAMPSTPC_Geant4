#pragma once
#include "TPCHelixTrack.hh"
#include <memory>

/// Shared limits on candidate length, skipped layers and spatial residuals.
struct TPCPatternOptions {
    int minClusters = 6;
    int maxMissingLayers = 2;
    double xyTolerance = 7.; // mm
    double zTolerance = 12.; // mm
    double maxSeedRms = 9.; // mm
};

/// Cluster indices proposed by one pattern finder before resolving shared clusters.
struct TPCCandidate {
    std::vector<int> indices; // event-local cluster indices
    std::string method;
};

/// Appends track hypotheses to a shared pool without claiming clusters.
/// Workers may call Propose concurrently on different events.
class TPCPatternFinder {
public:
    virtual ~TPCPatternFinder() = default;
    virtual std::string Name() const = 0;
    virtual void Propose(const std::vector<TPCHitCluster>& clusters,
                         const TPCPatternOptions& options,
                         std::vector<TPCCandidate>& pool) const = 0;
};

/// Seeds tracks in sparsely populated outer layers and follows them inward.
class TPCTrackFollowing final : public TPCPatternFinder {
public:
    std::string Name() const override { return "following"; }
    void Propose(const std::vector<TPCHitCluster>& clusters, const TPCPatternOptions& options,
                 std::vector<TPCCandidate>& pool) const override;
};

/// Votes for transverse circles through the beam axis and checks the longitudinal slope.
class TPCHoughTransform final : public TPCPatternFinder {
public:
    std::string Name() const override { return "hough"; }
    void Propose(const std::vector<TPCHitCluster>& clusters, const TPCPatternOptions& options,
                 std::vector<TPCCandidate>& pool) const override;
};

/// Collects proposals from the enabled finders, ranks helix seeds and resolves
/// competing claims so each selected cluster belongs to at most one track.
class TPCPatternRecognition {
public:
    TPCPatternOptions options;
    std::string Methods() const;
    void Add(std::shared_ptr<const TPCPatternFinder> finder);
    static TPCPatternRecognition Make(const std::string& mode);
    std::vector<TPCHelixTrack> Run(const std::vector<TPCHitCluster>& clusters) const;
    static std::vector<TPCHelixTrack> Select(const std::vector<TPCHitCluster>& clusters,
                                              const TPCPatternOptions& options,
                                              std::vector<TPCCandidate> pool);
private:
    std::vector<std::shared_ptr<const TPCPatternFinder>> finders_;
};
