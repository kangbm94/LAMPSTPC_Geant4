#include "GenfitManager.hh"
#include "TPCEventIO.hh"
#include "TPCParticleID.hh"
#include <SpacepointMeasurement.h>
#include <TFile.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <TGeoManager.h>
#include <TROOT.h>
#include <iostream>
#include <set>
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
    Check((std::abs(track.Pdg())==211 || std::abs(track.Pdg())==2212) &&
          track.Pdg()*seed.ChargeSign(1.)>0,"Incorrect particle hypothesis");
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
    if (exact) {
        const auto axis=track.ExtrapolateToBeamAxis();
        const auto& x=axis.position;
        const auto& p=axis.momentum;
        Check(x.Perp()<6. && x.Z() < -20. && x.Z() > -24., "Incorrect beam-line approach");
        Check(std::abs(x.X()*p.X()+x.Y()*p.Y())/p.Perp()<.01,"Not at transverse closest approach");
        Check(p.Mag()>start.momentum.Mag(),"Backward transport must restore energy");
    }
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

void CheckTiming(const char* file,bool enabled)
{
    GenfitManager manager;
    manager.Initialize(file,1.,"cluster",{},0,1.5,true,enabled,0.);
    auto event=Example();
    auto& t=event.tracks.front();
    t.length=319.;
    const double r=t.HelixRigidity(1.);
    const auto& gas=TPCGeometryManager::P20;
    const auto& triton=TPCParticleID::Lookup(1000010030);
    const auto& helium=TPCParticleID::Lookup(1000020030);
    // A signal just on the triton side of the boundary, with helium flight time.
    const double a=triton.ExpectedLoss(r,gas), b=helium.ExpectedLoss(r,gas);
    t.dEdx=100.*std::pow(a,.52)*std::pow(b,.48);
    const double dca=std::atan2(-t.helix_cy,-t.helix_cx);
    const double path=650.+(dca-t.phi0)*t.helix_r/std::cos(t.helix_dz);
    const double time=path/299.792458*std::hypot(1.,helium.massGeV/(2.*r));
    TTree tree("timing","TOF PID");
    tree.SetDirectory(nullptr);
    manager.Bind(tree);
    manager.Process(event);
    tree.Fill();
    event.tofHits.push_back({0,4,t.PositionAt(650.),time});
    manager.Process(event);
    tree.Fill();
    TTreeReader reader(&tree);
    TTreeReaderValue<std::vector<int>> pid(reader,"genfitPidPdg"),used(reader,"genfitUsedTOF");
    Check(reader.Next() && !used->at(0) && pid->at(0)==triton.absPdg,"Missing TOF fallback");
    Check(reader.Next() && bool(used->at(0))==enabled &&
          pid->at(0)==(enabled ? helium.absPdg : triton.absPdg),"Timing hypothesis selection");
}

void CheckIons(const char* file)
{
    GenfitManager manager;
    manager.Initialize(file,1.);
    auto event=Example();
    auto& t=event.tracks.front();
    const double rigidity=t.HelixRigidity(1.);
    const auto& gas=TPCGeometryManager::P20;
    TTree tree("ions","Measured PID");
    tree.SetDirectory(nullptr);
    manager.Bind(tree);
    for (const auto& h:TPCParticleID::Species()) {
        if (!h.IsIon()) continue;
        auto* part=TDatabasePDG::Instance()->GetParticle(h.absPdg);
        Check(part && part->Charge()==3*h.z && std::abs(part->Mass()-h.massGeV)<1.e-5,
              "Missing or incompatible ion in ROOT");
        t.dEdx=100.*h.ExpectedLoss(rigidity,gas);
        auto track=manager.MakeTrack(t,event.clusters);
        Check(track.Pdg()==h.absPdg && track.Fit(),"Ion hypothesis fit");
        const double p=track.ExtrapolateBy(0.).momentum.Mag();
        Check(std::abs(p/(rigidity*h.z)-1.)<.04,"Incorrect ion momentum from rigidity");
        Check(track.ExtrapolateToBeamAxis().momentum.Mag()>p,"Backward ion energy correction");
        if (h.absPdg!=TPCParticleID::deuteron && h.absPdg!=TPCParticleID::alpha) continue;
        Check(manager.Process(event)==1 && t.genfitCharge==h.z,"Incorrect d/He4 charge");
        tree.Fill();
    }
    t.dEdx=100.*TPCParticleID::Lookup(TPCParticleID::alpha).ExpectedLoss(rigidity,gas);
    t.clusterIndices.resize(2);
    Check(manager.Process(event)==0 && t.genfitCharge==2 &&
          std::abs(t.Momentum(1.)-2.*rigidity)<1.e-10,"Failed alpha fallback");
    tree.Fill();
    TTreeReader r(&tree);
    using Ints=TTreeReaderValue<std::vector<int>>;
    Ints pdg(r,"genfitPdg"),trial(r,"genfitTrialPdg"),offset(r,"genfitTrialOffset"),
         status(r,"genfitTrialStatus");
    TTreeReaderValue<std::vector<double>> score(r,"genfitTrialScore");
    for (int code:{TPCParticleID::deuteron,TPCParticleID::alpha}) {
        Check(r.Next() && pdg->at(0)==code && offset->at(0)==0 &&
              size_t(offset->at(1))==trial->size(),"Stored ion choice or offsets");
        std::set<int> successful;
        double best=INFINITY;
        int winner=0;
        for (size_t j=0;j<trial->size();++j) {
            if (status->at(j)!=1) continue;
            successful.insert(trial->at(j));
            if (score->at(j)<best) { best=score->at(j); winner=trial->at(j); }
        }
        Check(successful.count(TPCParticleID::deuteron) && successful.count(TPCParticleID::alpha)
              && winner==code,"Missing pair fit or higher score selected");
    }
    Check(r.Next() && pdg->at(0)==TPCParticleID::alpha &&
          std::all_of(status->begin(),status->end(),[](int v){return v==-1;}),"Failed ion trials");
}

void CheckPIDAndRetry(const char* file, double retry)
{
    GenfitManager manager;
    TPCFitOptions fit;
    fit.dEdxScale=.80;
    manager.Initialize(file,1.,"cluster",fit,0,retry);
    auto event=Example();
    auto& t=event.tracks.front();
    const auto& gas=TPCGeometryManager::P20;
    const double p=t.HelixMomentum(1.);
    t.dEdx=80.*gas.MeanLoss(p,.13957039);
    Check(manager.MakeTrack(t,event.clusters).Pdg()==211,"Pion dE/dx");
    t.dEdx=80.*gas.MeanLoss(p,.938272088);
    Check(manager.MakeTrack(t,event.clusters).Pdg()==2212,"Proton dE/dx");
    t.sense=1;
    Check(manager.MakeTrack(t,event.clusters,1.5).Pdg()==-2212,"Retry preserves PID and sign");
    t.clusterIndices.resize(2); // Force both fit attempts to fail.
    TTree tree("probe","Retry status");
    tree.SetDirectory(nullptr);
    manager.Bind(tree);
    Check(manager.Process(event)==0 && t.Momentum(1.)==p,"Failed proton fallback");
    tree.Fill();
    t.dEdx=0.;
    Check(manager.Process(event)==0,"Missing dE/dx fallback");
    tree.Fill();
    TTreeReader reader(&tree);
    TTreeReaderValue<std::vector<int>> pdg(reader,"genfitPdg"), initial(reader,"genfitInitialStatus"),
                                       status(reader,"genfitStatus");
    TTreeReaderValue<std::vector<double>> scale(reader,"genfitSeedScale");
    Check(reader.Next() && pdg->at(0)==-2212 && scale->at(0)==retry &&
          initial->at(0)==-1 && status->at(0)==-1,"Proton retry bookkeeping");
    Check(reader.Next() && pdg->at(0)==-211 && scale->at(0)==1.,"Pion must not retry");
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
    CheckIons(name);
    CheckTiming(name,true);
    CheckTiming(name,false);
    CheckPIDAndRetry(name,1.);
    CheckPIDAndRetry(name,1.5);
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
