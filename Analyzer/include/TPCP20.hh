#pragma once
#include "TPCGeometryManager.hh"

/// Mean ionization loss in P20 (keV/cm) for PID and reference curves in the dE/dx plots.
namespace tpc_p20 {
inline double MeanLoss(double momentum, double mass)
{
    return TPCGeometryManager::P20.MeanLoss(momentum,mass);
}
}
