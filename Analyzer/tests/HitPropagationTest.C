#include "../src/TPCHitPropagator.cc"
#include <iostream>

namespace propagation_test {
bool Close(double a,double b) { return std::abs(a-b)<1.e-7; }

bool Check(int sense)
{
    const double pi=std::acos(-1.);
    TPCHelixTrack t;
    t.fitted=true;
    t.helix_cx=200.;
    t.helix_r=100.;
    t.sense=sense;
    t.phi0=sense*pi;
    t.helix_dz=sense*.3;
    t.helix_z0=-50.;
    const double period=2.*pi*t.helix_r/std::cos(t.helix_dz);
    t.length=.75*period;
    TPCHitPropagator p;
    p.extension=0.;
    auto crossings=p.Crossings(t,std::hypot(100.,200.));
    if (crossings.size()!=2 || !Close(crossings[0].path,.25*period) ||
        !Close(crossings[1].path,.75*period) || !Close(crossings[0].direction.Mag(),1.) ||
        !Close(crossings[0].position.Y(),-sense*100.)) return false;
    if (p.Crossings(t,300.).size()!=1 || p.Crossings(t,100.).size()!=1 ||
        !p.Crossings(t,301.).empty() || !p.Crossings(t,99.).empty()) return false;

    p.extension=.5*period;
    if (p.Crossings(t,std::hypot(100.,200.)).size()!=4) return false;
    std::vector<TPCHitCluster> hits;
    for (double s:{1.2,-.2,.2,.4,.5,.6,1.3}) {
        auto pos=t.PositionAt(s*period);
        TPCHitCluster h;
        h.x=pos.X(); h.y=pos.Y(); h.z=pos.Z();
        hits.push_back(h);
    }
    hits[4].z+=13.;
    hits[5].x+=9.*std::cos(t.phi0+sense*1.2*pi);
    hits[5].y+=9.*std::sin(t.phi0+sense*1.2*pi);
    const std::vector<int> assigned{-1,-1,3,9,-1,-1,-1};
    const auto free=p.Find(t,3,hits,assigned);
    if (free.size()!=2 || free[0].cluster!=1 || free[1].cluster!=0 ||
        !Close(free[0].prediction.path,-.2*period) || !Close(free[1].prediction.path,1.2*period) ||
        !Close(free[1].score,0.)) return false;
    const auto all=p.Find(t,3,hits,assigned,true);
    if (all.size()!=3 || all[1].cluster!=3 || all[1].assignedTrack!=9) return false;

    // A concentric orbit has no isolated cylinder intersection.
    t.helix_cx=0.;
    t.helix_dz=0.;
    t.length=200.;
    p.extension=0.;
    const auto pos=t.PositionAt(50.);
    hits[0].x=pos.X(); hits[0].y=pos.Y(); hits[0].z=pos.Z();
    const auto flat=p.Find(t,3,{hits[0]},{-1});
    return p.Crossings(t,100.).empty() && flat.size()==1 && Close(flat[0].prediction.path,50.);
}
}

int HitPropagationTest()
{
    for (int sense:{-1,1}) if (!propagation_test::Check(sense)) {
        std::cerr<<"Propagation test failed for sense "<<sense<<'\n';
        return 1;
    }
    return 0;
}
