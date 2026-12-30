#pragma once
#include "TPCP20.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

/// Measured flight from the beam axis. An absent measurement contributes no time term.
struct TPCPIDTiming {
    double pathMM=0., timeNS=0., sigmaPs=300.;
    bool Valid() const {
        return pathMM>0. && timeNS>0. && sigmaPs>=0. && std::isfinite(pathMM+timeNS+sigmaPs);
    }
};

/// Charged-particle hypotheses for P20. Rigidity is p/|Z| in GeV/c per unit charge.
struct TPCParticleID {
    int absPdg;
    double massGeV;
    int z;
    const char* name;

    static constexpr int deuteron=1000010020, alpha=1000020040;
    static constexpr double logWidth=.11; // approximate core width of log(dE/dx)
    static constexpr const char* calibration="truncated80P20v1";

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

    // Piecewise-linear calibration of the expected truncated response only.
    // Outside the sampled range hold the endpoint response factor fixed.
    double Response(double rigidity) const
    {
        using Point=std::pair<double,double>;
        static const std::map<int,std::vector<Point>> bands{
#include "TPCDEdxBands.inc"
        };
        const auto& points=bands.at(absPdg);
        auto hi=std::lower_bound(points.begin(),points.end(),rigidity,
            [](const Point& p,double x){return p.first<x;});
        if (hi==points.begin()) return hi->second;
        if (hi==points.end()) return points.back().second;
        const auto& lo=*(hi-1);
        return lo.second+(hi->second-lo.second)*(rigidity-lo.first)/(hi->first-lo.first);
    }

    double ExpectedLoss(double rigidity, const TPCMaterial& gas,
                        double scale=tpc_p20::defaultDEdxScale) const
    {
        return (scale/tpc_p20::defaultDEdxScale)*Response(rigidity)*z*z*gas.MeanLoss(std::max(z*rigidity,.1*massGeV),massGeV);
    }

    double Distance(double dedx, double rigidity, const TPCMaterial& gas,
                        double scale=tpc_p20::defaultDEdxScale) const
    {
        return std::abs(std::log(.01*dedx/ExpectedLoss(rigidity,gas,scale))); // eV/mm to keV/cm
    }

    struct Scores {
        double dEdx=0., time=0.;
        double Combined() const { return dEdx+time; }
    };

    static size_t HypothesisCount(int sign,bool ions)
    {
        return ions && sign>0 ? Species().size() : 2;
    }

    // The mass/charge ratio predicts the time without first choosing a charge
    // from GenFit. Approximate propagation of a 4% rigidity uncertainty adds
    // to the hit resolution. A heavy-tailed penalty limits mismatched hits.
    Scores Components(double dedx, double rigidity, double scale, TPCPIDTiming tof={}) const
    {
        Scores score;
        if (dedx>0. && std::isfinite(dedx))
            score.dEdx=std::pow(Distance(dedx,rigidity,TPCGeometryManager::P20,scale)/logWidth,2);
        if (tof.Valid() && rigidity>0.) {
            const double u=massGeV/(z*rigidity);
            const double predicted=tof.pathMM/299.792458*std::hypot(1.,u);
            const double sigma=std::hypot(.001*tof.sigmaPs,.04*predicted*u*u/(1.+u*u));
            const double pull=(tof.timeNS-predicted)/std::max(sigma,1.e-6);
            score.time=4.*std::log1p(pull*pull/4.);
        }
        return score;
    }

    double Score(double dedx, double rigidity, double scale, TPCPIDTiming tof={}) const
    {
        return Components(dedx,rigidity,scale,tof).Combined();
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

    // The first candidate is the PID decision before refitting. Preserve the
    // d/alpha cross-check because their time predictions almost coincide.
    static std::vector<TPCParticleID> Candidates(double dedx, double rigidity, int sign,
                                                 int fixed, bool ions,
                                                 double scale=tpc_p20::defaultDEdxScale,
                                                 TPCPIDTiming tof={})
    {
        if (fixed) return {Lookup(fixed)};
        if (!(dedx>0.) || !std::isfinite(dedx) || !(rigidity>0.) || !std::isfinite(rigidity))
            return {Species().front()};
        std::vector<std::pair<double,size_t>> ranking;
        const size_t count=HypothesisCount(sign,ions);
        for (size_t i=0;i<count;++i)
            ranking.emplace_back(Species()[i].Score(dedx,rigidity,scale,tof),i);
        std::sort(ranking.begin(),ranking.end());
        if (count==2) return {Species()[ranking.front().second]};
        const double limit=ranking.front().first+4.;
        const auto& gas=TPCGeometryManager::P20;
        bool pair=.01*dedx>=Lookup(deuteron).ExpectedLoss(rigidity,gas,scale) &&
                  .01*dedx<=Lookup(alpha).ExpectedLoss(rigidity,gas,scale);
        for (auto [score,i]:ranking) {
            const int pdg=Species()[i].absPdg;
            if (score<=limit && (pdg==deuteron || pdg==alpha)) pair=true;
        }
        std::vector<TPCParticleID> result;
        for (auto [score,i]:ranking) {
            const auto& h=Species()[i];
            if (score<=limit || (pair && (h.absPdg==deuteron || h.absPdg==alpha)))
                result.push_back(h);
        }
        return result;
    }
};
