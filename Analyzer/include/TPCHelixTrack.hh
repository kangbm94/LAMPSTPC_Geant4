#pragma once
#include "TPCHitCluster.hh"
#include "TPCOwnership.hh"
#include "TPCResolution.hh"
#include "TVector3.h"
#include <cmath>
#include <limits>
#include <string>
#include <vector>

/// Status, energy loss and state at the first measurement from the P20 Kalman filter.
struct TPCKalmanResult {
    enum Status { Disabled=0, Success=1, NoFit=-1, InvalidPath=-2, InvalidState=-3 };
    Status status = Disabled;
    static constexpr double missing = std::numeric_limits<double>::quiet_NaN();
    double momentum = missing, sigmaP = missing, mass = missing, loss = missing; // GeV
    TVector3 position{missing,missing,missing}, direction{missing,missing,missing};
};

/// Represents a track from its initial helix seed through the chi-square fit.
/// Keeps ordered cluster indices, fit diagnostics and optional momentum corrections.
struct TPCHelixTrack {
    TPCKalmanResult kalman;
    int genfitCharge = 0; // signed charge selected by PID, including failed fits
    double genfitP = TPCKalmanResult::missing; // GeV/c at closest approach to the beam axis
    std::vector<int> clusterIndices; // inner to outer
    std::string method;
    int patternflag = -1; // 0 following, 1 beam-axis Hough, 2 secondary Hough
    static int PatternFlag(const std::string& name)
    {
        if (name=="following") return 0;
        if (name=="hough") return 1;
        if (name=="secondaryHough") return 2;
        return -1;
    }
    double helix_cx = 0., helix_cy = 0., helix_r = 0.; // mm
    double helix_z0 = 0., helix_dz = 0.; // mm at s=0, pitch angle in radians
    double phi0 = 0.; // angle about circle centre at s=0
    int sense = 0; // +1 counterclockwise, -1 clockwise
    double edep = 0., length = 0., dEdx = 0.; // total eV, helix span (mm), truncated eV/mm
    double seedRms = 0.; // combined circle and longitudinal residual, mm
    bool fitted = false;
    int ndf = 0;
    int fitIterations = 0;
    bool fitConverged = false;
    double seedChi2 = std::numeric_limits<double>::quiet_NaN();
    double chi2 = std::numeric_limits<double>::quiet_NaN();

    tpc_performance::ClusterQuality truth; // post-fit association only

    // Signed 3D path length in mm from the first projection, inner to outer.
    TVector3 PositionAt(double distance) const
    {
        const double phi = phi0 + sense*distance*std::cos(helix_dz)/helix_r;
        return {helix_cx+helix_r*std::cos(phi),helix_cy+helix_r*std::sin(phi),
                helix_z0+distance*std::sin(helix_dz)};
    }

    TVector3 DirectionAt(double distance) const
    {
        const double cosPitch = std::cos(helix_dz);
        const double phi = phi0 + sense*distance*cosPitch/helix_r;
        return {-sense*cosPitch*std::sin(phi),sense*cosPitch*std::cos(phi),std::sin(helix_dz)};
    }

    int ChargeSign(double bz) const { return bz>0. ? -sense : bz<0. ? sense : 0; }

    // GeV/c for Bz in tesla, radius in mm and charge in units of e.
    static double Momentum(double bz, double charge, double radius, double pitch)
    {
        return 0.000299792458*std::abs(bz*charge)*radius/std::cos(pitch);
    }
    double HelixRigidity(double bz) const { return Momentum(bz,1.,helix_r,helix_dz); }
    double HelixMomentum(double bz) const { return HelixRigidity(bz)*std::max(1,std::abs(genfitCharge)); }
    double Momentum(double bz) const
    {
        if (std::isfinite(genfitP)) return genfitP;
        return kalman.status==TPCKalmanResult::Success ? kalman.momentum : HelixMomentum(bz);
    }

    // Fill event-indexed pull arrays at the clusters assigned to this fit.
    void FillPulls(const std::vector<TPCHitCluster>& clusters, const TPCFitOptions& options,
                   std::vector<double>& xy, std::vector<double>& z) const;
    bool Initialize(const std::vector<TPCHitCluster>& clusters);
    // Ratio of summed energy to summed sensitive paths for the lowest 80% in E/path.
    double TruncatedDEdx(const std::vector<TPCHitCluster>& clusters) const;
    static constexpr const char* dEdxMetadata = "dEdx=truncated80LayerPath";
    double Incidence(const TPCHitCluster& c) const;
    TPCResolution Resolution(const TPCHitCluster& c, double readoutZ = -600.) const;
    bool FitChi2(const std::vector<TPCHitCluster>& clusters, const TPCFitOptions& options = {});
    bool FitChi2(const std::vector<TPCHitCluster>& clusters, double scale)
    {
        return FitChi2(clusters,TPCFitOptions{scale});
    }
};
