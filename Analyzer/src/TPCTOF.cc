#include "../include/TPCTOF.hh"
#include "TTree.h"
#include <algorithm>
#include <random>
#include <stdexcept>

namespace tpc_performance {
void TOFResult::Bind(TTree& tree)
{
    tree.Branch("tofStatus",&status);
    tree.Branch("tofHitIndex",&index);
    tree.Branch("tofDetector",&detector);
    tree.Branch("tofSegment",&segment);
    tree.Branch("tofResidual",&distance);
    tree.Branch("tofPath",&path);
    tree.Branch("tofTime",&time);
    tree.Branch("tofBeta",&beta);
    tree.Branch("tofPOverQ",&pOverQ);
    tree.Branch("tofMass2",&mass2);
    tree.Branch("tofMass2OverQ2",&mass2OverQ2);
}

void TOFResult::Measure(double momentum, int absCharge, int sign)
{
    if (!(momentum>0.) || !std::isfinite(momentum) || absCharge<1 || std::abs(sign)!=1) return;
    pOverQ=sign*momentum/absCharge;
    if (index<0 || !(path>0.) || !(time>0.) || !std::isfinite(path+time)) return;
    beta=path/(299.792458*time);
    // Keep beta > 1 and the corresponding negative m^2 from timing fluctuations.
    mass2=momentum*momentum*(1./(beta*beta)-1.);
    mass2OverQ2=mass2/(absCharge*absCharge);
    status=1;
}

std::vector<TOFResult> TOFMatcher::Match(const std::vector<TPCHelixTrack>& tracks,
                                         const std::vector<Hit>& hits, int eventID, double sigmaPs)
{
    struct Pair { size_t track, hit; double distance, path; };
    std::vector<Pair> pairs;
    for (size_t i=0;i<tracks.size();++i) {
        const auto& t=tracks[i];
        const double r=t.helix_r, d=std::hypot(t.helix_cx,t.helix_cy);
        if (!t.fitted || !(r>0.) || !(d>0.) || !(t.length>0.) ||
            std::abs(t.sense)!=1 || !(std::abs(t.helix_dz)<std::acos(-1.)/2.)) continue;
        // Path from the nearest beam-axis approach to the first fitted point.
        const double phi=std::atan2(-t.helix_cy,-t.helix_cx);
        const double scale=r/std::cos(t.helix_dz);
        const double start=t.sense*scale*std::remainder(t.phi0-phi,2.*std::acos(-1.));
        for (size_t j=0;j<hits.size();++j) {
            const auto& h=hits[j];
            if (!(h.time>0.) || !std::isfinite(h.time+h.position.Mag2()) || h.segment<0) continue;
            double s;
            if (h.detector==0) {
                // First outward crossing at the measured barrel radius.
                const double rho=h.position.Perp();
                const double u=(rho-(d-r))*(rho+(d-r))/(4.*d*r);
                if (!(u>=0. && u<=1.)) continue;
                s=2.*scale*std::asin(std::sqrt(u))-start;
            } else if (h.detector==1 && t.helix_dz>0.) {
                // Each forward bar has its own measured z plane.
                s=(h.position.Z()-t.helix_z0)/std::sin(t.helix_dz);
            } else continue;
            if (!(s>=t.length && s+start>0.)) continue;
            const double residual=(t.PositionAt(s)-h.position).Mag();
            if (residual<=matchWindow) pairs.push_back({i,j,residual,s+start});
        }
    }
    // Assign closest pairs first. One measured time belongs to at most one track.
    std::stable_sort(pairs.begin(),pairs.end(),[](const Pair& a,const Pair& b){
        return a.distance<b.distance;
    });
    std::vector<TOFResult> result(tracks.size());
    std::vector<bool> used(hits.size());
    std::mt19937 rng(0x544f4600u+static_cast<unsigned>(eventID));
    std::normal_distribution<double> gaussian;
    std::vector<double> times;
    for (const auto& hit:hits) times.push_back(hit.time+sigmaPs*.001*gaussian(rng));
    for (const auto& pair:pairs) {
        auto& m=result[pair.track];
        if (m.index>=0 || used[pair.hit]) continue;
        used[pair.hit]=true;
        const auto& hit=hits[pair.hit];
        m.index=pair.hit;
        m.detector=hit.detector;
        m.segment=hit.segment;
        m.distance=pair.distance;
        m.path=pair.path;
        m.time=times[pair.hit];
    }
    return result;
}

TOFMatcher::TOFMatcher(TTreeReader& reader,TTree& tree) : hitReader(reader,tree)
{
    for (auto key:{"helix_cx","helix_cy","helix_z0","helix_phi0","helix_sense"})
        if (!tree.GetBranch(key)) return;
    cx=std::make_unique<D>(reader,"helix_cx");
    cy=std::make_unique<D>(reader,"helix_cy");
    z0=std::make_unique<D>(reader,"helix_z0");
    phi=std::make_unique<D>(reader,"helix_phi0");
    sense=std::make_unique<I>(reader,"helix_sense");
}

TOFMatcher::HitReader::HitReader(TTreeReader& reader,TTree& tree)
{
    for (auto key:{"TOFX","TOFY","TOFZ","TOFTime","TOFDetector","TOFSegment"})
        if (!tree.GetBranch(key)) return;
    x=std::make_unique<D>(reader,"TOFX");
    y=std::make_unique<D>(reader,"TOFY");
    z=std::make_unique<D>(reader,"TOFZ");
    time=std::make_unique<D>(reader,"TOFTime");
    detector=std::make_unique<I>(reader,"TOFDetector");
    segment=std::make_unique<I>(reader,"TOFSegment");
}

void TOFMatcher::Read(int eventID,double sigmaPs,double bz,const Ints& fitted,
                      const Reals& radius,const Reals& pitch,const Reals& length)
{
    signs.assign(fitted.size(),0);
    matches.assign(fitted.size(),{});
    if (!sense) return;
    std::vector<TPCHelixTrack> tracks(fitted.size());
    for (size_t i=0;i<tracks.size();++i) {
        auto& t=tracks[i];
        t.fitted=fitted[i];
        t.sense=(**sense).at(i);
        t.helix_cx=(**cx).at(i);
        t.helix_cy=(**cy).at(i);
        t.helix_z0=(**z0).at(i);
        t.phi0=(**phi).at(i);
        t.helix_r=radius.at(i);
        t.helix_dz=pitch.at(i);
        t.length=length.at(i);
        if (std::abs(t.sense)==1) signs[i]=t.ChargeSign(bz);
    }
    matches=Match(tracks,hitReader.Read(),eventID,sigmaPs);
}

std::vector<TOFMatcher::Hit> TOFMatcher::HitReader::Read() const
{
    if (!time) return {};
    const size_t n=(**time).size();
    if ((**detector).size()!=n || (**segment).size()!=n || (**x).size()!=n ||
        (**y).size()!=n || (**z).size()!=n) throw std::runtime_error("Inconsistent TOF hit arrays");
    std::vector<Hit> hits;
    for (size_t j=0;j<n;++j)
        hits.push_back({(**detector)[j],(**segment)[j],{(**x)[j],(**y)[j],(**z)[j]},(**time)[j]});
    return hits;
}

TOFResult TOFMatcher::Result(size_t i,double momentum,int absCharge) const
{
    auto m=matches.at(i);
    m.Measure(momentum,absCharge,signs.at(i));
    return m;
}
}
