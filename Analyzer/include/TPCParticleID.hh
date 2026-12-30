#pragma once
#include "TPCGeometryManager.hh"
#include <cmath>

/// Unit-charge pion/proton hypothesis shared by the two momentum filters.
struct TPCParticleID {
    int absPdg;
    double massGeV;

    // Signed log-distance difference at the helix momentum (GeV/c).
    // Positive scores favor protons. Invalid inputs retain the pion fallback.
    static double ProtonScore(double dedx, double p, const TPCMaterial& gas)
    {
        if (!(dedx>0.) || !std::isfinite(dedx) || !(p>0.) || !std::isfinite(p)) return NAN;
        auto distance = [&](double mass) {
            // Convert eV/mm to keV/cm and use the measured P20 response scale.
            const double expected=.8*gas.MeanLoss(std::max(p,.1*mass),mass);
            return std::abs(std::log(.01*dedx/expected));
        };
        return distance(pionMass)-distance(protonMass);
    }

    static TPCParticleID FromDedx(double dedx, double p, const TPCMaterial& gas)
    {
        return ProtonScore(dedx,p,gas)>0. ? TPCParticleID{2212,protonMass} : TPCParticleID{211,pionMass};
    }

private:
    static constexpr double pionMass=.13957039, protonMass=.938272088;
};
