#include "../src/XiReconstruction.cc"
#include <set>

namespace xi_checks {
using namespace xi_reco;

// Build exact trajectories with first measurements downstream of the vertices.
TPCHelixTrack MakeTrack(const TVector3& start, const TVector3& p, int charge, double bz)
{
    TPCHelixTrack track;
    track.fitted = true;
    track.sense = bz>0. ? -charge : charge;
    track.helix_r = p.Perp()/(0.000299792458*std::abs(bz));
    track.helix_dz = std::atan2(p.Z(),p.Perp());
    track.phi0 = p.Phi()-track.sense*std::acos(-1.)/2.;
    track.helix_cx = start.X()-track.helix_r*std::cos(track.phi0);
    track.helix_cy = start.Y()-track.helix_r*std::sin(track.phi0);
    track.phi0 += track.sense*75.*std::cos(track.helix_dz)/track.helix_r;
    track.helix_z0 = start.Z()+75.*std::sin(track.helix_dz);
    return track;
}

TLorentzVector Decay(const TLorentzVector& parent, double mass, TVector3 direction)
{
    const double e = (parent.M2()+mass*mass-pionMass*pionMass)/(2.*parent.M());
    TLorentzVector daughter(direction.Unit()*std::sqrt(e*e-mass*mass),e);
    daughter.Boost(parent.BoostVector());
    return daughter;
}

bool CheckPID()
{
    // Equal fitted momenta and opposite charges, no generated information.
    std::vector<TPCHelixTrack> tracks{
        MakeTrack({0.,0.,0.},{.5,0.,0.},1,1.),
        MakeTrack({0.,0.,0.},{0.,.5,0.},-1,1.)
    };
    tracks[0].dEdx=550.; // 5.5 keV/cm
    tracks[1].dEdx=190.;
    auto result=Reconstruct(tracks,1.);
    if (result.pid!=std::vector<PID>{PID::Proton,PID::Pion} ||
        result.lambdas.size()!=1 || result.lambdas.front().pdg!=3122) return false;
    std::swap(tracks[0].dEdx,tracks[1].dEdx);
    result=Reconstruct(tracks,1.);
    if (result.lambdas.size()!=1 || result.lambdas.front().pdg!=-3122) return false;
    // The two log distances coincide at the geometric mean of the scaled bands.
    tracks[0].dEdx=tracks[1].dEdx=100.*Cuts{}.pidScale*std::sqrt(
        tpc_p20::MeanLoss(.5,pionMass)*tpc_p20::MeanLoss(.5,protonMass));
    result=Reconstruct(tracks,1.);
    if (result.pid!=std::vector<PID>{PID::Ambiguous,PID::Ambiguous} ||
        result.lambdas.size()!=2) return false;
    tracks[0].dEdx=0.;
    tracks[1].dEdx=std::numeric_limits<double>::quiet_NaN();
    result=Reconstruct(tracks,1.);
    return result.pid==std::vector<PID>{PID::Unavailable,PID::Unavailable} &&
           result.lambdas.size()==2;
}

bool CheckDisplaced(double bz,int sign)
{
    const TVector3 vertex(170.,40.,-390.);
    auto p=MakeTrack(vertex,{.7,0.,.1},sign,bz);
    const auto pi=MakeTrack(vertex,{0.,.2,-.04},-sign,bz);
    // The first fitted projection precedes the physical vertex by 55 mm.
    p.phi0-=p.sense*130.*std::cos(p.helix_dz)/p.helix_r;
    p.helix_z0-=130.*std::sin(p.helix_dz);
    p.length=280.;
    p.dEdx=430.;
    Cuts old;
    old.baryonSearch=0.;
    if (!Reconstruct({p,pi},bz,old).lambdas.empty()) return false;
    const auto result=Reconstruct({p,pi},bz);
    if (result.lambdas.size()!=1) return false;
    const auto& v=result.lambdas.front().lambdaVertex;
    if (std::abs(v.s-55.)>1.e-3 || (v.position-vertex).Mag()>1.e-3) return false;
    p.length=54.;
    return Reconstruct({p,pi},bz).lambdas.empty();
}

bool CheckPair(double bz)
{
    std::vector<TPCHelixTrack> tracks;
    for (int sign : {1,-1}) {
        const TLorentzVector xi(sign,0.,0.,std::hypot(1.,xiMass));
        const auto lambda = Decay(xi,lambdaMass,{0.,double(sign),0.});
        const auto proton = Decay(lambda,protonMass,{0.,0.,double(sign)});
        const TVector3 vXi(30.*sign,0.,-450.);
        const TVector3 vLambda = vXi + 60.*lambda.Vect().Unit();
        tracks.push_back(MakeTrack(vLambda,proton.Vect(),sign,bz));
        tracks.push_back(MakeTrack(vLambda,(lambda-proton).Vect(),-sign,bz));
        tracks.push_back(MakeTrack(vXi,(xi-lambda).Vect(),-sign,bz));
    }
    for (size_t i=0; i<tracks.size(); ++i) tracks[i].dEdx=i%3==0 ? 500. : 200.;
    const auto result = Reconstruct(tracks,bz);
    bool found = false;
    for (const auto& pair : result.pairs) {
        const auto& a = result.cascades.at(pair.xiIndex);
        const auto& b = result.cascades.at(pair.antiXiIndex);
        if (std::set<int>{a.baryon,a.pion,a.bachelor,b.baryon,b.pion,b.bachelor}.size()!=6) return false;
        if (a.baryon==0 && a.pion==1 && a.bachelor==2 && b.baryon==3 && b.pion==4 && b.bachelor==5) {
            found = std::abs(a.xi.M()-xiMass)<1.e-6 && std::abs(b.xi.M()-xiMass)<1.e-6 &&
                    std::abs(a.lambda.M()-lambdaMass)<1.e-6 && pair.momentum.P()<1.e-5 &&
                    (a.xiVertex.position-TVector3(30.,0.,-450.)).Mag()<1.e-3;
        }
    }
    // A proton-like bachelor must not enter either cascade as a pion.
    tracks[2].dEdx=2000.;
    const auto rejected=Reconstruct(tracks,bz);
    if (rejected.pid[2]!=PID::Proton || !rejected.pairs.empty()) return false;
    for (const auto& c : rejected.cascades) if (c.bachelor==2) return false;
    tracks[2].dEdx=200.;
    tracks[0].fitted = false;
    return found && Reconstruct(tracks,bz).pairs.empty();
}
}

int XiTest()
{
    if (!xi_checks::CheckPID()) return 1;
    for (double bz : {1.,-1.}) {
        if (!xi_checks::CheckPair(bz)) return 2;
        for (int sign : {1,-1}) if (!xi_checks::CheckDisplaced(bz,sign)) return 3;
    }
    return 0;
}
