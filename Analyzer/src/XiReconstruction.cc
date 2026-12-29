#include "../include/XiReconstruction.hh"
#include "../include/TPCP20.hh"
#include <algorithm>
#include <cmath>
#include <limits>

namespace xi_reco {
namespace {
struct FlightLine {
    TVector3 start, direction;
    TVector3 PositionAt(double s) const { return start+s*direction; }
    TVector3 DirectionAt(double) const { return direction; }
};

TLorentzVector FourMomentum(const TPCHelixTrack& track, double distance, double mass, double bz)
{
    const double p = track.Momentum(bz);
    return {p*track.DirectionAt(distance),std::hypot(p,mass)};
}

double LowerBound(const TPCHelixTrack& track)
{
    return -std::min(2000.,std::acos(-1.)*track.helix_r/std::cos(track.helix_dz));
}

double LowerBound(const FlightLine&) { return -2000.; }

// Back-extrapolate to the first half turn. Allow roughly one layer of
// uncertainty at the inner end of a fitted track.
template<class First>
Vertex Closest(const First& a, const TPCHelixTrack& b, double highA)
{
    const double lowA = LowerBound(a), lowB = LowerBound(b);
    constexpr double highB = forwardAllowance;
    Vertex best{0.,0.,std::numeric_limits<double>::infinity(),{}};
    // Different starting distances cover multiple intersections of curved paths.
    for (double start : {0.,-120.,-400.}) {
        double s = std::max(start,lowA), t = std::max(start,lowB);
        for (int iteration=0; iteration<32; ++iteration) {
            const auto x = a.PositionAt(s), y = b.PositionAt(t), delta = x-y;
            const double dca = delta.Mag();
            if (dca<best.dca) best = {s,t,dca,(x+y)*.5};
            if (dca<1.e-6) break;
            // Solve the closest approach of the two local tangent lines,
            // then shorten the step if curvature spoils the improvement.
            const auto u = a.DirectionAt(s), v = b.DirectionAt(t);
            const double uv = u.Dot(v), du = delta.Dot(u), dv = delta.Dot(v);
            const double det = std::max(1.e-10,1.-uv*uv);
            double ds = std::clamp(s+(uv*dv-du)/det,lowA,highA)-s;
            const double dt = std::clamp(t+dv+uv*ds,lowB,highB)-t;
            ds = std::clamp(s+uv*dt-du,lowA,highA)-s;
            if (std::hypot(ds,dt)<1.e-5) break;
            double scale = 1.;
            while (scale>1.e-4 && (a.PositionAt(s+ds*scale)-b.PositionAt(t+dt*scale)).Mag2()>=delta.Mag2())
                scale *= .5;
            if (scale<=1.e-4) break;
            s += ds*scale;
            t += dt*scale;
        }
    }
    return best;
}

Vertex LambdaVertex(const TPCHelixTrack& baryon, const TPCHelixTrack& pion, const Cuts& cuts)
{
    const auto first = Closest(baryon,pion,forwardAllowance);
    // A displaced baryon track can include inner clusters preceding its
    // production. Only retry a failed DCA pinned to the forward boundary.
    if (first.dca<=cuts.maxDca || first.s<forwardAllowance-1.e-6 ||
        !std::isfinite(baryon.length)) return first;
    const double limit = std::min(baryon.length,cuts.baryonSearch);
    if (limit<=forwardAllowance) return first;
    const auto retry = Closest(baryon,pion,limit);
    // Require an interior minimum and a tighter DCA for this extra search.
    if (retry.s>forwardAllowance && retry.s<limit && retry.dca<.5*cuts.maxDca) return retry;
    return first;
}

bool Disjoint(const Candidate& a, const Candidate& b)
{
    for (int i : {a.baryon,a.pion,a.bachelor})
        if (i==b.baryon || i==b.pion || i==b.bachelor) return false;
    return true;
}
}

Vertex CascadeVertex(const Candidate& lambda, const TPCHelixTrack& bachelor)
{
    const FlightLine flight{lambda.lambdaVertex.position,lambda.lambda.Vect().Unit()};
    return Closest(flight,bachelor,0.);
}

PID Identify(double momentum, double dEdxEVPerMM, const Cuts& cuts)
{
    if (!std::isfinite(momentum) || momentum<.1*pionMass || momentum>1000.*pionMass ||
        !std::isfinite(dEdxEVPerMM) || dEdxEVPerMM<=0.) return PID::Unavailable;

    // Compare fractional deviations in log space. Below beta*gamma=0.1
    // hold the proton reference at the edge of the Bethe validity range.
    const double measured = .01*dEdxEVPerMM; // keV/cm
    auto distance = [&](double mass) {
        const double expected = cuts.pidScale*tpc_p20::MeanLoss(std::max(momentum,.1*mass),mass);
        return std::abs(std::log(measured/expected));
    };
    const double pion = distance(pionMass), proton = distance(protonMass);
    if (std::abs(pion-proton)<=cuts.pidAmbiguity) return PID::Ambiguous;
    return pion<proton ? PID::Pion : PID::Proton;
}

Result Reconstruct(const std::vector<TPCHelixTrack>& tracks, double bz, const Cuts& cuts)
{
    Result result;
    result.pid.reserve(tracks.size());
    for (const auto& track : tracks)
        result.pid.push_back(track.fitted ? Identify(track.Momentum(bz),track.dEdx,cuts) : PID::Unavailable);

    // Test each allowed mass assignment before doing the vertex searches.
    for (int i=0; i<int(tracks.size()); ++i) {
        const auto& baryon = tracks[i];
        if (!baryon.fitted || result.pid[i]==PID::Pion) continue;
        const int sign = baryon.ChargeSign(bz);
        for (int j=0; j<int(tracks.size()); ++j) {
            const auto& pion = tracks[j];
            if (!pion.fitted || result.pid[j]==PID::Proton || sign==pion.ChargeSign(bz)) continue;
            const auto v0 = LambdaVertex(baryon,pion,cuts);
            if (v0.dca>cuts.maxDca) continue;
            const auto lambda = FourMomentum(baryon,v0.s,protonMass,bz)
                              + FourMomentum(pion,v0.t,pionMass,bz);
            Candidate candidate{3122*sign,i,j,-1,v0,{},lambda,{},int(result.lambdas.size())};
            result.lambdas.push_back(candidate);
            if (std::abs(lambda.M()-lambdaMass)>cuts.lambdaWindow || lambda.P()==0.) continue;

            for (int k=0; k<int(tracks.size()); ++k) {
                const auto& bachelor = tracks[k];
                if (!bachelor.fitted || result.pid[k]==PID::Proton ||
                    k==j || bachelor.ChargeSign(bz)!=-sign) continue;
                const auto vertex = CascadeVertex(candidate,bachelor);
                if (vertex.s>=0. || vertex.dca>cuts.maxDca) continue;
                candidate.pdg = 3312*sign;
                candidate.bachelor = k;
                candidate.xiVertex = vertex;
                candidate.xi = lambda + FourMomentum(bachelor,vertex.t,pionMass,bz);
                result.cascades.push_back(candidate);
            }
        }
    }
    // Retain all cascade masses. Only the pair combinations use a Xi mass window.
    for (size_t i=0; i<result.cascades.size(); ++i) {
        const auto& a = result.cascades[i];
        if (a.pdg!=3312 || std::abs(a.xi.M()-xiMass)>cuts.xiWindow) continue;
        for (size_t j=0; j<result.cascades.size(); ++j) {
            const auto& b = result.cascades[j];
            if (b.pdg!=-3312 || std::abs(b.xi.M()-xiMass)>cuts.xiWindow || !Disjoint(a,b)) continue;
            result.pairs.push_back({int(i),int(j),a.xi+b.xi});
        }
    }
    return result;
}
}
