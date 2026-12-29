#include "../include/TPCKalmanFilter.hh"
#include <array>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace tpc_kalman {
// Moving transverse planes perpendicular to the reference XY tangent.
// u is along its left normal, z is absolute. Angles are in radians and
// heading is relative to the reference tangent. s is transverse arc in mm.
// InvP is signed relative to the reference curvature. An early noisy update
// can pass through zero. Only the final state must agree with the fitted sign.
enum Coordinate { U, Z, Heading, Dip, InvP, N };
using State = std::array<double,N>;
using Covariance = std::array<State,N>;
constexpr double pion = .13957039, proton = .938272088;

struct Plane {
    double s, u, z, sigmaU, sigmaZ;
};

double ChooseMass(const TPCHelixTrack& track, double p, const TPCMaterial& gas)
{
    // Same response scale as Xi PID. Only measured charge and curvature enter.
    if (!(track.dEdx>0.) || !std::isfinite(track.dEdx)) return pion;
    auto distance = [&](double mass) {
        const double expected = .8*gas.MeanLoss(std::max(p,.1*mass),mass);
        return std::abs(std::log(.01*track.dEdx/expected));
    };
    return distance(proton)<distance(pion) ? proton : pion;
}

bool Physical(const State& x)
{
    return std::isfinite(x[U]+x[Z]+x[Heading]+x[Dip]+x[InvP]) &&
           std::abs(x[Heading])<1.47 && std::abs(x[Dip])<1.56;
}

struct Transport {
    const TPCHelixTrack& t;
    const TPCGeometryManager& geometry;
    double mass, field, curvature;

    TVector3 Position(const State& x, double s) const
    {
        const double phi=t.phi0+curvature*s;
        const double radius=t.helix_r-t.sense*x[U];
        return {t.helix_cx+radius*std::cos(phi),t.helix_cy+radius*std::sin(phi),x[Z]};
    }

    // Actual 3D path increment divided by the reference XY increment.
    double Stretch(const State& x) const
    {
        return (1.-curvature*x[U])/(std::cos(x[Heading])*std::cos(x[Dip]));
    }

    // ds is negative. The backward prediction restores the energy lost
    // during forward motion. Use the relativistic E-p relation at each step.
    State Step(const State& x, double ds, const TPCMaterial& gas, double& gain) const
    {
        const double inv=std::abs(x[InvP]), invBeta=std::hypot(1.,mass*inv);
        const double path=ds*Stretch(x);
        auto stoppingPower=[&](double inverseP) {
            const double p=1./std::clamp(std::abs(inverseP),.001/mass,10./mass);
            return 1.e-7*gas.MeanLoss(p,mass); // keV/cm to GeV/mm
        };
        // Divide p_new^2 = p^2 + dE*(2E+dE) by p^2 to stay finite even
        // at the straight-line limit of the signed curvature estimate.
        auto corrected=[&](double deltaE) {
            const double f=inv*deltaE;
            return x[InvP]/std::sqrt(1.+f*(2.*invBeta+f));
        };
        const double midInv=corrected(-.5*path*stoppingPower(inv));
        const double midHeading=x[Heading]+.5*(field*path*midInv-curvature*ds);
        const double midU=x[U]+.5*path*std::cos(x[Dip])*std::sin(x[Heading]);
        const double length=ds*(1.-curvature*midU)/(std::cos(midHeading)*std::cos(x[Dip]));
        gain=-length*stoppingPower(midInv);
        return {x[U]+length*std::cos(x[Dip])*std::sin(midHeading),
                x[Z]+length*std::sin(x[Dip]),
                x[Heading]+field*length*midInv-curvature*ds,
                x[Dip],corrected(gain)};
    }

    bool Predict(State& x, Covariance& cov, double s, double ds, double& loss) const
    {
        const auto& gas=geometry.MaterialAt(Position(x,s));
        double gain=0.;
        const auto next=Step(x,ds,gas,gain);
        if (!Physical(next) || !(gain>=0.) || !(Stretch(next)>0.)) return false;

        // Differentiate the same transport used by the state, including the
        // curvature and stopping-power dependence on inverse momentum.
        Covariance f{}, fp{}, predicted{};
        for (int j=0;j<N;++j) {
            const double h=j==InvP ? std::max(.01,std::abs(x[j]))*1.e-5 : j==U ? 1.e-4 : 1.e-6;
            if (j==Z) { f[Z][Z]=1.; continue; }
            State plus=x, minus=x;
            plus[j]+=h; minus[j]-=h;
            double unused;
            const auto a=Step(plus,ds,gas,unused), b=Step(minus,ds,gas,unused);
            for (int i=0;i<N;++i) f[i][j]=(a[i]-b[i])/(2.*h);
        }
        for (int i=0;i<N;++i) for (int j=0;j<N;++j) for (int k=0;k<N;++k)
            fp[i][j]+=f[i][k]*cov[k][j];
        for (int i=0;i<N;++i) for (int j=0;j<N;++j) for (int k=0;k<N;++k)
            predicted[i][j]+=fp[i][k]*f[j][k];

        // Projected multiple scattering. Evaluate the logarithmic Highland
        // correction over the full gas path, then distribute variance by ds.
        const double cosDip=std::cos(x[Dip]), dl=ds*Stretch(x);
        const double invBeta=std::hypot(1.,mass*x[InvP]);
        const double logTerm=1.+.038*std::log(t.length/gas.radiationLength*invBeta*invBeta);
        const double width=.0136*invBeta*x[InvP]*logTerm;
        const double variance=width*width*std::abs(dl)/gas.radiationLength;
        auto scatter=[&](int pos,int angle,double lever,double q) {
            predicted[pos][pos]+=q*lever*lever/3.;
            predicted[angle][angle]+=q;
            predicted[pos][angle]+=q*lever/2.;
            predicted[angle][pos]+=q*lever/2.;
        };
        scatter(U,Heading,dl*cosDip,variance/(cosDip*cosDip));
        scatter(Z,Dip,dl/cosDip,variance);
        x=next;
        cov=predicted;
        loss+=gain;
        return true;
    }
};

// Sequential independent u and z observations. The Joseph form keeps the
// covariance symmetric and positive through tightly spaced measurements.
bool Update(State& x, Covariance& p, int axis, double value, double sigma)
{
    const double r=sigma*sigma, innovation=value-x[axis], v=p[axis][axis]+r;
    if (!(v>0.) || !std::isfinite(v)) return false;
    const State row=p[axis];
    for (int i=0;i<N;++i) {
        const double ki=row[i]/v;
        x[i]+=ki*innovation;
        for (int j=0;j<=i;++j) {
            const double kj=row[j]/v;
            p[j][i]=p[i][j]=p[i][j]-ki*row[j]-kj*row[i]+ki*kj*v;
        }
    }
    return true;
}
}

TPCKalmanResult TPCKalmanFilter::Filter(const std::vector<TPCHitCluster>& clusters,
                                        const TPCHelixTrack& t, const TPCFitOptions& fit) const
{
    using namespace tpc_kalman;
    using Result=TPCKalmanResult;
    if (!enabled) return {};
    if (!Valid()) return {Result::InvalidState};
    if (!t.fitted || t.clusterIndices.size()<3) return {Result::NoFit};
    const double seed=t.HelixMomentum(bz);
    if (!(seed>0.) || !std::isfinite(seed) || !(t.length>0.) || std::abs(t.sense)!=1)
        return {Result::InvalidPath};
    const double k=t.sense/t.helix_r;
    const double mass=massGeV>0. ? massGeV : ChooseMass(t,seed,geometry.MaterialAt(t.PositionAt(0.)));
    const Transport transport{t,geometry,mass,t.sense*std::abs(bz)*.000299792458,k};
    std::vector<Plane> planes;
    planes.reserve(t.clusterIndices.size());
    double previous=t.phi0, s=0.;
    for (int index:t.clusterIndices) {
        const auto& c=clusters.at(index);
        const double dx=c.x-t.helix_cx, dy=c.y-t.helix_cy;
        const double phi=std::atan2(dy,dx);
        s+=std::remainder(phi-previous,2.*std::acos(-1.))/k;
        previous=phi;
        const auto sigma=fit.adaptive ? t.Resolution(c,fit.readoutZ) :
                                       TPCResolution{1.,1./std::cos(t.helix_dz)};
        const double u=t.sense*(t.helix_r-std::hypot(dx,dy));
        if (!std::isfinite(s+u+c.z) || !(sigma.sigmaXY>0.) || !(sigma.sigmaZ>0.))
            return {Result::InvalidPath};
        planes.push_back({s,u,c.z,fit.resolution*sigma.sigmaXY,fit.resolution*sigma.sigmaZ});
    }
    // Sort only the measurement planes. Membership and the stored helix order
    // remain unchanged, including tracks with multiple clusters on one layer.
    std::stable_sort(planes.begin(),planes.end(),[](const Plane& a,const Plane& b){return a.s>b.s;});
    const auto& last=planes.front();
    if (!(last.s>planes.back().s)) return {Result::InvalidPath};
    State x{last.u,last.z,0.,t.helix_dz,1./seed};
    Covariance p{};
    // The last measurement initializes position once. Use broad direction and
    // inverse momentum priors, without reusing the global fit covariance.
    p[U][U]=last.sigmaU*last.sigmaU; p[Z][Z]=last.sigmaZ*last.sigmaZ;
    p[Heading][Heading]=p[Dip][Dip]=.1*.1;
    p[InvP][InvP]=.5*.5*x[InvP]*x[InvP];
    if (!Physical(x) || !(transport.Stretch(x)>0.)) return {Result::InvalidState};
    double loss=0.;
    s=last.s;
    for (size_t i=1;i<planes.size();++i) {
        const auto& plane=planes[i];
        const double distance=(s-plane.s)*transport.Stretch(x);
        if (!(distance>=0.) || distance>1.e5) return {Result::InvalidPath};
        const int steps=std::max(1,int(std::ceil(distance/20.)));
        const double ds=(plane.s-s)/steps;
        for (int j=0;j<steps;++j) {
            if (!transport.Predict(x,p,s,ds,loss)) return {Result::InvalidState};
            s+=ds;
        }
        s=plane.s;
        if (!Update(x,p,U,plane.u,plane.sigmaU) || !Update(x,p,Z,plane.z,plane.sigmaZ) ||
            !Physical(x) || !(transport.Stretch(x)>0.)) return {Result::InvalidState};
    }
    if (!(x[InvP]>0.)) return {Result::InvalidState};
    const double momentum=1./x[InvP];
    const double sigmaP=std::sqrt(p[InvP][InvP])*momentum*momentum;
    if (!(sigmaP>0.) || !std::isfinite(momentum+sigmaP+loss)) return {Result::InvalidState};
    const double azimuth=t.phi0+k*s+t.sense*std::acos(-1.)/2.+x[Heading];
    const TVector3 direction{std::cos(azimuth)*std::cos(x[Dip]),std::sin(azimuth)*std::cos(x[Dip]),
                             std::sin(x[Dip])};
    return {Result::Success,momentum,sigmaP,mass,loss,transport.Position(x,s),direction};
}

void TPCKalmanFilter::Run(const std::vector<TPCHitCluster>& clusters,
                          std::vector<TPCHelixTrack>& tracks, const TPCFitOptions& fit) const
{
    if (!Valid()) throw std::invalid_argument("Invalid Kalman field or mass");
    for (auto& t:tracks) t.kalman=enabled ? Filter(clusters,t,fit) : TPCKalmanResult{};
}

std::string TPCKalmanFilter::Metadata() const
{
    if (!enabled) return "energyLoss=off";
    std::ostringstream out;
    out<<std::setprecision(17)<<"energyLoss=kalmanP20V1 kalmanBz="<<bz<<" kalmanMassGeV="<<massGeV;
    return out.str();
}

TPCKalmanFilter TPCKalmanFilter::FromMetadata(const std::string& settings)
{
    TPCKalmanFilter filter;
    std::istringstream input(settings);
    for (std::string token;input>>token;) {
        const auto split=token.find('=');
        if (split==std::string::npos) continue;
        const auto key=token.substr(0,split), value=token.substr(split+1);
        if (key=="energyLoss") {
            if (value!="kalmanP20V1" && value!="off" && value!="genfit") throw std::invalid_argument("Unknown energy loss model");
            filter.enabled=value=="kalmanP20V1";
        } else if (key=="kalmanBz") filter.bz=std::stod(value);
        else if (key=="kalmanMassGeV") filter.massGeV=std::stod(value);
    }
    if (!filter.Valid()) throw std::invalid_argument("Invalid stored Kalman field or mass");
    return filter;
}
