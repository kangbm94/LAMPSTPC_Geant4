#pragma once
#include "TPCP20.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

/// Charged-particle hypotheses for P20. Rigidity is p/|Z| in GeV/c per unit charge.
struct TPCParticleID {
    int absPdg;
    double massGeV;
    int z;
    const char* name;

    static constexpr int deuteron=1000010020, alpha=1000020040;
    static constexpr double logWidth=.20; // provisional log(dE/dx) scale for PID comparisons

    static const std::array<TPCParticleID,8>& Species()
    {
        // Ground-state nuclear masses from G4NucleiProperties::GetNuclearMass (11.5).
        static constexpr std::array<TPCParticleID,8> table{{
            {211, .13957039, 1, "pi"},
            {2212, .938272088, 1, "proton"},
            {deuteron, 1.875612793, 1, "deuteron"},
            {1000010030, 2.808920906, 1, "triton"},
            {1000020030, 2.808391377, 2, "He3"},
            {alpha, 3.727379105, 2, "He4"},
            {1000030060, 5.601518250, 3, "Li6"},
            {1000030070, 6.533832504, 3, "Li7"}
        }};
        return table;
    }

    static const TPCParticleID& Lookup(int code)
    {
        for (const auto& h:Species()) if (h.absPdg==code) return h;
        throw std::invalid_argument("Expected a pion, proton, d, t, He3, He4, Li6 or Li7 PDG code");
    }

    bool IsIon() const { return absPdg>=1000000000; }

    double ExpectedLoss(double rigidity, const TPCMaterial& gas,
                        double scale=tpc_p20::defaultDEdxScale) const
    {
        return scale*z*z*gas.MeanLoss(std::max(z*rigidity,.1*massGeV),massGeV);
    }

    double Distance(double dedx, double rigidity, const TPCMaterial& gas,
                        double scale=tpc_p20::defaultDEdxScale) const
    {
        return std::abs(std::log(.01*dedx/ExpectedLoss(rigidity,gas,scale))); // eV/mm to keV/cm
    }

    // Keep the unit-charge classifier for the standalone P20 filter and pion/proton study.
    static double ProtonScore(double dedx, double p, const TPCMaterial& gas,
                              double scale=tpc_p20::defaultDEdxScale)
    {
        if (!(dedx>0.) || !std::isfinite(dedx) || !(p>0.) || !std::isfinite(p)) return NAN;
        return Species()[0].Distance(dedx,p,gas,scale)-Species()[1].Distance(dedx,p,gas,scale);
    }

    static TPCParticleID FromDedx(double dedx, double p, const TPCMaterial& gas,
                              double scale=tpc_p20::defaultDEdxScale)
    {
        return Species()[ProtonScore(dedx,p,gas,scale)>0. ? 1 : 0];
    }

    // Ordered by distance from the measured band. The d and alpha hypotheses
    // have nearly equal mass per charge, so always cross-check that pair.
    static std::vector<TPCParticleID> Candidates(double dedx, double rigidity, int sign,
                                                  int fixed, bool ions,
                                                  double scale=tpc_p20::defaultDEdxScale)
    {
        if (fixed) return {Lookup(fixed)};
        const auto& gas=TPCGeometryManager::P20;
        if (!ions || sign<0 || !(dedx>0.) || !std::isfinite(dedx) ||
            !(rigidity>0.) || !std::isfinite(rigidity))
            return {FromDedx(dedx,rigidity,gas,scale)};
        auto ordered=Species();
        auto distance=[&](const auto& h) { return h.Distance(dedx,rigidity,gas,scale); };
        std::stable_sort(ordered.begin(),ordered.end(),[&](const auto& a,const auto& b) {
            return distance(a)<distance(b);
        });
        const double limit=distance(ordered.front())+logWidth;
        const auto& d=Lookup(deuteron);
        const auto& he=Lookup(alpha);
        // Also test the pair between the two bands, even when another isotope
        // happens to be closer to the observed energy deposition.
        const bool pair=distance(d)<=limit || distance(he)<=limit ||
            (.01*dedx>=d.ExpectedLoss(rigidity,gas,scale) && .01*dedx<=he.ExpectedLoss(rigidity,gas,scale));
        std::vector<TPCParticleID> result;
        for (const auto& h:ordered)
            if (distance(h)<=limit || (pair && (h.absPdg==deuteron || h.absPdg==alpha)))
                result.push_back(h);
        return result;
    }
};
