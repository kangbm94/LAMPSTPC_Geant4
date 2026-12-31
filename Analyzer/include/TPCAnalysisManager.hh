#pragma once
#include "TPCHitClustering.hh"
#include "TPCTOF.hh"
#include "TPCParticleID.hh"
#include "TPCPatternRecognition.hh"
#include "TPCSecondarySearch.hh"
#include "TPCClusterRefit.hh"
#include "TPCKalmanFilter.hh"
#include <memory>
#include <string>

class GenfitManager;

/// Holds the pad hits, clusters and tracks for one event, with index maps between
/// stages and optional Monte Carlo ownership data.
struct TPCEvent {
    int eventID = -1;
    std::vector<TPCHit> hits;
    std::vector<TPCHitCluster> clusters;
    std::vector<TPCHelixTrack> tracks;
    std::vector<int> hitCluster, clusterTrack, trackNClusters;
    std::vector<int> ownerOffset, ownerTrackID, ownerNElectrons;
    tpc_performance::Ownership ownership;

    std::vector<tpc_performance::TOFMatcher::Hit> tofHits;

    void Associate();
};

/// Fits each track seed to its assigned clusters using the configured resolution model.
class TPCTrackFit : public TPCFitOptions {
public:
    void Run(const std::vector<TPCHitCluster>& clusters, std::vector<TPCHelixTrack>& tracks) const;
};

/// Runs optional outlier removal before searching for unassigned clusters.
/// Each enabled step refits the affected tracks.
class TPCFinalization {
public:
    bool propagationSearch = false;
    TPCHitPropagator propagation;
    TPCClusterRemoval removal;

    TPCClusterRefit Pass(const TPCFitOptions& fit, int minClusters) const
    {
        return {propagation,fit,removal,propagationSearch,minClusters};
    }

    void Run(const std::vector<TPCHitCluster>& clusters, std::vector<TPCHelixTrack>& tracks,
             const TPCFitOptions& fit, int minClusters=TPCPatternOptions{}.minClusters) const
    {
        if (removal.enabled || propagationSearch) Pass(fit,minClusters).Run(clusters,tracks);
    }
};

/// Selects the exported geometry, hit covariance model and particle hypothesis for GenFit.
struct GenfitSettings {
    std::string geometry; // nonempty selects GenFit instead of the P20 filter
    std::string covariance = "cluster";
    int absPdg = 0; // 0 selects hypotheses from dE/dx and rigidity
    double retryScale = 1.5; // 1 disables the second baryon/ion fit
    bool ions = true;
    bool useTOF = true;
    double tofSigmaPs = tpc_performance::TOFMatcher::defaultSigmaPs;

    std::string PIDMetadata() const
    {
        return std::string(" pidCalibration=")+TPCParticleID::calibration+
               " genfitUseTOF="+std::to_string(useTOF)+" tofSigmaPs="+std::to_string(tofSigmaPs);
    }
};

/// Coordinates clustering, pattern recognition, fitting and momentum correction.
/// Run reads ROOT events, distributes reconstruction across workers and writes results in input order.
class TPCAnalysisManager {
public:
    static constexpr int defaultWorkers = 10;
    int workers = defaultWorkers;
    explicit TPCAnalysisManager(const std::string& method = "hybrid");
    TPCHitClustering clustering;
    TPCPatternRecognition recognition;
    TPCSecondarySearch secondarySearch;
    TPCTrackFit fit;
    TPCFinalization finalization;
    TPCKalmanFilter energyLoss;
    GenfitSettings genfit;

    // EventDisplay optionally captures the initial fits before cluster changes.
    // Workers stop before TGeo. Sequential callers and previews use Process.
    void Reconstruct(TPCEvent& event, std::vector<TPCHelixTrack>* beforeRefit = nullptr) const;
    void Process(TPCEvent& event, std::vector<TPCHelixTrack>* beforeRefit = nullptr) const;
    void InitializeGenfit();
    static std::string DefaultOutput(const std::string& input);
    // source is auto, smeared or unsmeared. An empty output derives a name from input.
    void Run(const std::string& input, const std::string& output = "",
             const std::string& source = "auto") const;
private:
    std::shared_ptr<GenfitManager> OpenGenfit() const;
    std::shared_ptr<GenfitManager> liveGenfit_;
};
