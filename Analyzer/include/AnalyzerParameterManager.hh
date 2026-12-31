#pragma once

#include "LAMPSParameterManager.hh"
#include "TPCAnalysisManager.hh"
#include "XiReconstruction.hh"
#include "TPCTOF.hh"

namespace analyzer {

/// Loads the Analyzer manifest, applies command-line overrides and validates
/// the settings shared by tracking, displays and performance studies.
struct AnalyzerParameterManager {
    using Overrides = LAMPSParameterManager::Overrides;
    void Load(const std::filesystem::path& config, const Overrides& overrides = {});

    std::string source, method, policy, condition;
    int palette = 0; // Zero keeps ROOT's current palette.
    double tofSigmaPs = tpc_performance::TOFMatcher::defaultSigmaPs;
    std::string performanceMode = "elementary";
    double bz, mass, x, y, z, diffusionT, diffusionL;
    int workers, track, cluster, stride;
    int eventDisplayBufferCount = 100;
    long long entry, maxEvents;
    bool secondary, recover, includeAssigned;
    std::string energyLoss;
    TPCHitClustering clustering;
    TPCFitOptions fit;
    GenfitSettings genfit;
    TPCHitPropagator propagation;
    TPCClusterRemoval removal;
    xi_reco::Cuts xi;
};
}
