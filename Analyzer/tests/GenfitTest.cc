#include "GenfitManager.hh"
#include "TPCEventIO.hh"
#include <SpacepointMeasurement.h>
#include <TFile.h>
#include <TGeoManager.h>
#include <TROOT.h>
#include <iostream>
#include <stdexcept>

namespace {
void Check(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}

void Geometry(const char* file)
{
    TGeoManager geo("test","GenFit test in cm");
    auto* material=new TGeoMaterial("argon",39.948,18.,.00166);
    auto* medium=new TGeoMedium("gas",1,material);
    geo.SetTopVolume(geo.MakeBox("world",medium,300.,300.,300.));
    geo.CloseGeometry();
    TFile output(file,"CREATE");
    Check(!output.IsZombie() && geo.Write()>0,"Geometry export failed");
}

TPCEvent Example()
{
    TPCEvent event;
    TPCHelixTrack seed;
    seed.fitted=true;
    seed.helix_r=1400.;
    seed.helix_cx=120.;
    seed.helix_cy=-seed.helix_r;
    seed.phi0=std::acos(-1.)/2;
    seed.helix_dz=.18;
    seed.sense=-1;
    for (int i=0; i<30; ++i) {
        const auto pos=seed.PositionAt(11.*i);
        TPCHitCluster c;
        c.layer=i;
        c.x=pos.X(); c.y=pos.Y(); c.z=pos.Z(); c.edep=1000.;
        c.sigmaX=.5; c.sigmaY=.6; c.sigmaZ=.8; c.covXY=.08;
        event.clusters.push_back(c);
        seed.clusterIndices.push_back(i);
    }
    event.tracks.push_back(seed);
    return event;
}

void Exercise(GenfitManager& manager, const TPCEvent& event, bool exact)
{
    auto seed=event.tracks.at(0);
    Check(seed.fitted && seed.clusterIndices.size()>6,"Expected fitted seed");
    const auto last=seed.clusterIndices.back();
    seed.clusterIndices.pop_back();
    const auto mid=seed.clusterIndices.size()/2;
    const auto missing=seed.clusterIndices[mid];
    seed.clusterIndices.erase(seed.clusterIndices.begin()+mid);
    auto track=manager.MakeTrack(seed,event.clusters);
    Check(track.Pdg()==211*seed.ChargeSign(1.),"Incorrect particle sign");
    Check(track.Fit(),"Initial GenFit fit failed");
    auto hit=manager.MakeHit(event.clusters.at(missing),missing,seed);
    const auto near=track.ExtrapolateToPoint(hit.Position());
    Check((near.position-hit.Position()).Mag()<(exact ? .2 : 10.),"Bad closest approach");
    Check(std::abs((near.position-hit.Position()).Dot(near.momentum.Unit()))<.05,
          "Closest approach is not perpendicular to the momentum");
    track.InsertHit(mid,hit);
    Check(!track.IsFitted(),"Stale fit after insertion");
    track.AddHit(manager.MakeHit(event.clusters.at(last),last,seed));
    bool duplicate=false;
    try { track.AddHit(hit); } catch (const std::invalid_argument&) { duplicate=true; }
    Check(duplicate && track.Hits().size()==seed.clusterIndices.size()+2,"Duplicate protection");
    Check(track.Fit(),"Refit failed");
    const auto start=track.ExtrapolateBy(0.);
    for (double s : {-5.,50.}) {
        const auto result=track.ExtrapolateBy(s);
        const auto delta=result.position-start.position;
        Check(std::abs(delta.Mag()-std::abs(s))<.2 && s*delta.Dot(start.momentum)>0.,
              "Path sign or length conversion failed");
        Check(std::abs(result.momentum.Mag()/seed.HelixMomentum(1.)-1.)<(exact ? .02 : .25),
              "Momentum or field conversion failed");
        if (exact) Check((result.position-seed.PositionAt(s)).Mag()<.2,"Bad helical propagation");
    }
    Check((track.ExtrapolateBy(0.).position-start.position).Mag()<1.e-8,"Query mutated fit");
    Check((track.ExtrapolateBy(0.,-1).position-track.Hits().back().Position()).Mag()<10.,
          "Incorrect final measurement");
    std::cout<<"Closest approach residual "<<(near.position-hit.Position()).Mag()
             <<" mm, refit "<<track.Hits().size()<<" clusters, p = "
             <<start.momentum.Mag()<<" GeV/c\n";
}
}

int main(int argc, char** argv)
try {
    gROOT->SetBatch(true);
    if (argc==3) {
        GenfitManager manager;
        manager.Initialize(argv[1],1.);
        TFile input(argv[2],"READ");
        auto* tree=input.Get<TTree>("tree");
        Check(tree,"Missing input tree");
        tpc_io::PadReader reader(tree,tpc_io::PadPrefix(*tree,"auto"));
        auto event=reader.Read(0);
        TPCAnalysisManager().Process(event);
        Exercise(manager,event,false);
        return 0;
    }
    const char* name="genfit-test-geometry.root";
    Geometry(name);
    const auto event=Example();
    for (std::string model : {"cluster","constant","adaptive"}) {
        GenfitManager manager;
        manager.Initialize(name,1.,model);
        const auto hit=manager.MakeHit(event.clusters.front(),0,event.tracks.front());
        const auto measurement=hit.Measurement();
        Check(std::abs(measurement->getRawHitCoords()(0)-12.)<1.e-8,"mm to cm");
        if (model=="cluster")
            Check(std::abs(measurement->getRawHitCov()(0,1)-.0008)<1.e-10,"mm^2 to cm^2");
        if (model=="constant")
            Check(std::abs(measurement->getRawHitCov()(2,2)-.01)<1.e-10,"Constant covariance");
        Exercise(manager,event,true);
        auto processed=event;
        auto& track=processed.tracks.front();
        Check(manager.Process(processed)==1 && std::isfinite(track.genfitP) &&
              track.Momentum(1.)==track.genfitP, "GenFit momentum selection");
        track.clusterIndices.resize(2);
        Check(manager.Process(processed)==0 && !std::isfinite(track.genfitP) &&
              track.Momentum(1.)==track.HelixMomentum(1.), "Failed GenFit fallback");
    }
    std::filesystem::remove(name);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
