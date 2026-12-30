#pragma once
#include "TPCGeometryManager.hh"
#include <cmath>

/// Unit-charge pion/proton hypothesis shared by the two momentum filters.
struct TPCParticleID {
    int absPdg;
    double massGeV;

    // Use only the measured dE/dx (eV/mm) and helix momentum (GeV/c).
    static TPCParticleID FromDedx(double dedx, double p, const TPCMaterial& gas)
    {
        constexpr TPCParticleID pion{211,.13957039}, proton{2212,.938272088};
        if (!(dedx>0.) || !std::isfinite(dedx) || !(p>0.) || !std::isfinite(p)) return pion;
        auto distance = [&](double mass) {
            // Convert eV/mm to keV/cm and use the measured P20 response scale.
            const double expected=.8*gas.MeanLoss(std::max(p,.1*mass),mass);
            return std::abs(std::log(.01*dedx/expected));
        };
        return distance(proton.massGeV)<distance(pion.massGeV) ? proton : pion;
    }
};
