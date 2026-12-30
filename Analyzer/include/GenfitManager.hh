#pragma once

#include "LAMPSGenfitTrack.hh"
#include "TPCHelixTrack.hh"
#include <filesystem>
#include <memory>
#include <string>

class TTree;
class TGeoManager;
struct TPCEvent;
struct TPCParticleID;
namespace genfit { class ConstField; }

/// Loads the TGeo geometry and magnetic field, converts TPC clusters into GenFit
/// measurements and records refit results. Run on the event writer thread
/// because TGeo uses the current navigator.
class GenfitManager {
public:
    GenfitManager();
    ~GenfitManager();
    GenfitManager(const GenfitManager&) = delete;
    GenfitManager& operator=(const GenfitManager&) = delete;

    void Initialize(const std::filesystem::path& geometry, double bzTesla,
                    const std::string& covariance = "cluster", TPCFitOptions fit = {},
                    int absPdg = 0, double retryScale = 1.5, bool ions = true,
                    bool useTOF = true, double tofSigmaPs = 300.);
    LAMPSGenfitHit MakeHit(const TPCHitCluster& cluster, int index,
                           const TPCHelixTrack& seed) const;
    LAMPSGenfitTrack MakeTrack(const TPCHelixTrack& seed,
                               const std::vector<TPCHitCluster>& clusters,
                               double seedScale = 1.) const;
    void Bind(TTree& tree);
    std::size_t Process(TPCEvent& event);

private:
    /// Selects how to compute the measurement covariance for each GenFit hit.
    enum class Model { Cluster, Adaptive, Constant };
    Model model_ = Model::Cluster;
    TPCFitOptions fit_;
    LAMPSGenfitTrack BuildTrack(const TPCHelixTrack&, const std::vector<TPCHitCluster>&,
                                const TPCParticleID&, double scale) const;
    bool ions_ = true, useTOF_ = true;
    double tofSigmaPs_ = 300.;
    std::vector<int> usedTOF_, pidPdg_;
    int absPdg_ = 0;
    double retryScale_ = 1.5;
    double bz_ = 0.;
    std::unique_ptr<TGeoManager> geometry_;
    std::unique_ptr<genfit::ConstField> field_;
    std::vector<int> status_, pdg_, initialStatus_;
    std::vector<int> charge_, trialOffsets_, trialPdg_, trialStatus_;
    std::vector<double> trialScore_, trialChi2Ndf_, trialScale_;
    std::vector<double> seedScale_, firstP_;
    std::vector<double> x_, y_, z_, px_, py_, pz_, chi2_, ndf_;
};
