#pragma once
#include "TPCGeometryManager.hh"

/// Mean ionization loss in P20 (keV/cm) for PID and reference curves in the dE/dx plots.
namespace tpc_p20 {
// Detector response for the 80% truncated estimator. Transport uses the full mean.
inline constexpr double defaultDEdxScale = .58;
inline double MeanLoss(double momentum, double mass)
{
    return TPCGeometryManager::P20.MeanLoss(momentum,mass);
}
}
