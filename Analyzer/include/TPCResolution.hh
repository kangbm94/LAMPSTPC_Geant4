#pragma once
#include "TPCP20.hh"
#include <string>

/// Transverse and longitudinal standard deviations in mm at a cluster projection.
struct TPCResolution {
    double sigmaXY, sigmaZ;
};

/// Selects constant or track-dependent uncertainties and the readout plane used for drift distance.
struct TPCFitOptions {
    double resolution = 1.; // common scale in adaptive mode, mm in constant mode
    bool adaptive = true;
    double readoutZ = -600.; // mm
    double dEdxScale = tpc_p20::defaultDEdxScale; // relative tuning of the calibrated PID curves

    static TPCFitOptions FromMetadata(const std::string& metadata);
    std::string Metadata() const;
};
