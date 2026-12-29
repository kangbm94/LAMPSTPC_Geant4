#include "../src/TPCHelixTrack.cc"
#include "../src/TPCResolution.cc"
#include "../src/TPCTrackFit.cc"
#include "../src/TPCKalmanFilter.cc"
#include <iostream>

// Generate a slowing proton with small forward steps in global Cartesian
// coordinates. The filter sees only its measured points and the helix fit.
int KalmanTest()
{
    TPCKalmanFilter filter;
    const auto& gas=filter.geometry.MaterialAt({100.,20.,-300.});
    if (std::string(gas.name)!="P20" || gas.radiationLength<141000. ||
        std::abs(gas.MeanLoss(.5,.938272088)-6.9094)>.005 ||
        &gas!=&filter.geometry.MaterialAt({-410.,90.,200.})) return 1;
    for (int sign:{-1,1}) {
        constexpr double mass=.938272088, start=.17, h=.1;
        const double dip=sign*.35, theta0=.12;
        double p=start, theta=theta0;
        const TVector3 first{130.,40.,-75.};
        TVector3 pos=first;
        std::vector<TPCHitCluster> clusters;
        TPCHelixTrack track;
        for (int i=0;i<=4000;++i) {
            if (i%100==0) {
                TPCHitCluster c;
                c.x=pos.X(); c.y=pos.Y(); c.z=pos.Z();
                c.edep=.80*gas.MeanLoss(p,mass)*1000.;
                track.clusterIndices.push_back(clusters.size());
                clusters.push_back(c);
            }
            if (i==4000) break;
            const double delta=sign*.000299792458*h/p;
            pos+=h*TVector3(std::cos(dip)*std::cos(theta+delta/2.),
                            std::cos(dip)*std::sin(theta+delta/2.),std::sin(dip));
            theta+=delta;
            const double energy=std::hypot(mass,p)-gas.MeanLoss(p,mass)*1.e-7*h;
            p=std::sqrt(energy*energy-mass*mass);
        }
        if (!track.Initialize(clusters) || !track.FitChi2(clusters)) return 2;
        const auto seed=track.HelixMomentum(1.);
        std::vector<TPCHelixTrack> tracks{track};
        filter.enabled=false;
        filter.Run(clusters,tracks,{});
        if (tracks[0].Momentum(1.)!=seed || tracks[0].kalman.status!=TPCKalmanResult::Disabled) return 3;
        filter.enabled=true;
        filter.bz=sign;
        filter.massGeV=sign>0 ? mass : 0.;
        const auto settings=TPCKalmanFilter::FromMetadata(filter.Metadata());
        if (!settings.enabled || settings.bz!=sign || settings.massGeV!=filter.massGeV) return 4;
        filter.Run(clusters,tracks,{});
        const auto& corrected=tracks[0];
        const auto& k=corrected.kalman;
        std::cout<<"Seed "<<seed<<" corrected "<<k.momentum<<" expected "<<start
                 <<" GeV/c, energy loss "<<1000.*k.loss<<" MeV\n";
        const double energyLoss=std::hypot(start,mass)-std::hypot(p,mass);
        if (k.status!=TPCKalmanResult::Success || k.mass!=mass || !(k.sigmaP>0.) ||
            std::abs(k.momentum-start)>=std::abs(seed-start) ||
            std::abs(k.loss/energyLoss-1.)>.1 || (k.position-first).Mag()>.5 ||
            std::abs(k.direction.Mag()-1.)>1.e-10 || std::abs(k.direction.Phi()-theta0)>.01 ||
            std::abs(k.direction.Z()-std::sin(dip))>.01) return 5;
        if (corrected.Momentum(sign)!=k.momentum || corrected.HelixMomentum(sign)!=seed ||
            track.chi2!=corrected.chi2 || track.clusterIndices!=corrected.clusterIndices) return 6;
        filter.enabled=false;
        filter.Run(clusters,tracks,{});
        if (tracks[0].Momentum(sign)!=seed || std::isfinite(tracks[0].kalman.momentum)) return 7;
    }
    filter.enabled=true;
    if (filter.Filter({},TPCHelixTrack{},{}).status!=TPCKalmanResult::NoFit) return 8;
    filter.bz=0.;
    if (filter.Valid()) return 9;
    return 0;
}
