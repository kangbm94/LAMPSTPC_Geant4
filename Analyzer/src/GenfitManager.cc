#include "GenfitManager.hh"
#include "TPCParticleID.hh"
#include "TPCAnalysisManager.hh"
#include <ConstField.h>
#include <FieldManager.h>
#include <MaterialEffects.h>
#include <TGeoMaterialInterface.h>
#include <TDirectory.h>
#include <TGeoManager.h>
#include <TTree.h>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

GenfitManager::GenfitManager() = default;

GenfitManager::~GenfitManager()
{
    if (field_) {
        genfit::MaterialEffects::destruct();
        genfit::FieldManager::getInstance()->destruct();
    }
}

void GenfitManager::Initialize(const std::filesystem::path& file, double bz,
                               const std::string& covariance, TPCFitOptions fit, int absPdg,
                               double retryScale)
{
    if (geometry_ || gGeoManager || genfit::FieldManager::getInstance()->isInitialized() ||
        genfit::MaterialEffects::getInstance()->isInitialized())
        throw std::logic_error("A geometry or GenFit service is already active");
    if (!std::filesystem::is_regular_file(file))
        throw std::invalid_argument("Missing GenFit geometry: "+file.string());
    if (!std::isfinite(bz) || bz==0. || !std::isfinite(fit.readoutZ) ||
        !std::isfinite(fit.resolution) || fit.resolution<=0.)
        throw std::invalid_argument("Invalid GenFit field or resolution");
    if (absPdg!=0 && absPdg!=211 && absPdg!=2212)
        throw std::invalid_argument("GenfitAbsPdg must be 0, 211 or 2212");
    if (!std::isfinite(retryScale) || retryScale<1.)
        throw std::invalid_argument("GenfitRetryScale must be finite and at least 1");
    if (covariance=="cluster") model_=Model::Cluster;
    else if (covariance=="adaptive") model_=Model::Adaptive;
    else if (covariance=="constant") model_=Model::Constant;
    else throw std::invalid_argument("GenfitCovariance must be cluster, adaptive or constant");

    TDirectory::TContext context;
    geometry_.reset(TGeoManager::Import(file.string().c_str()));
    if (!geometry_ || !geometry_->GetTopVolume() || !geometry_->IsClosed() ||
        TGeoManager::GetDefaultUnits()!=TGeoManager::kRootUnits)
        throw std::runtime_error("Expected a closed TGeo geometry in cm: "+file.string());
    bz_=bz;
    fit_=fit;
    absPdg_=absPdg;
    retryScale_=retryScale;
    field_=std::make_unique<genfit::ConstField>(0.,0.,10.*bz); // T to kG
    genfit::FieldManager::getInstance()->init(field_.get());
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());
}

LAMPSGenfitHit GenfitManager::MakeHit(const TPCHitCluster& c, int index,
                                     const TPCHelixTrack& seed) const
{
    if (!field_) throw std::logic_error("Initialize GenfitManager first");
    TMatrixDSym cov(3);
    if (model_==Model::Cluster) {
        cov(0,0)=c.sigmaX*c.sigmaX;
        cov(1,1)=c.sigmaY*c.sigmaY;
        cov(2,2)=c.sigmaZ*c.sigmaZ;
        cov(0,1)=cov(1,0)=c.covXY;
    } else {
        // geometryV1 provides one transverse width. Use it for each XY axis.
        const auto r=model_==Model::Adaptive ? seed.Resolution(c,fit_.readoutZ) : TPCResolution{1.,1.};
        cov(0,0)=cov(1,1)=std::pow(fit_.resolution*r.sigmaXY,2);
        cov(2,2)=std::pow(fit_.resolution*r.sigmaZ,2);
    }
    return {index,c.layer,{c.x,c.y,c.z},c.edep,cov};
}

LAMPSGenfitTrack GenfitManager::MakeTrack(const TPCHelixTrack& t,
                                         const std::vector<TPCHitCluster>& clusters,
                                         double seedScale) const
{
    if (!field_) throw std::logic_error("Initialize GenfitManager first");
    if (!t.fitted || !(t.helix_r>0.) || std::abs(t.sense)!=1)
        throw std::invalid_argument("GenFit requires a fitted helix");
    // Always seed from the helix, independently of the optional P20 correction.
    const double p=t.HelixMomentum(bz_);
    const int pdg=absPdg_ ? absPdg_ : TPCParticleID::FromDedx(t.dEdx,p,TPCGeometryManager::P20).absPdg;
    // Scale only the seed. Keep the measured dE/dx hypothesis and hit sequence fixed.
    LAMPSGenfitTrack result({t.PositionAt(0.),seedScale*p*t.DirectionAt(0.)},
                             t.ChargeSign(bz_)*pdg);
    for (int index : t.clusterIndices) result.AddHit(MakeHit(clusters.at(index),index,t));
    return result;
}

void GenfitManager::Bind(TTree& tree)
{
    tree.Branch("genfitStatus",&status_);
    tree.Branch("genfitInitialStatus",&initialStatus_);
    tree.Branch("genfitSeedScale",&seedScale_);
    tree.Branch("genfitFirstP",&firstP_);
    tree.Branch("genfitPdg",&pdg_);
    tree.Branch("genfitX",&x_);
    tree.Branch("genfitY",&y_);
    tree.Branch("genfitZ",&z_);
    tree.Branch("genfitPx",&px_);
    tree.Branch("genfitPy",&py_);
    tree.Branch("genfitPz",&pz_);
    tree.Branch("genfitChi2",&chi2_);
    tree.Branch("genfitNdf",&ndf_);
}

std::size_t GenfitManager::Process(TPCEvent& event)
{
    if (!field_) throw std::logic_error("Initialize GenfitManager first");
    const auto n=event.tracks.size();
    status_.assign(n,0);
    pdg_.assign(n,0);
    initialStatus_.assign(n,0);
    for (auto* values : {&seedScale_,&firstP_,&x_,&y_,&z_,&px_,&py_,&pz_,&chi2_,&ndf_})
        values->assign(n,std::numeric_limits<double>::quiet_NaN());
    std::size_t converged=0;
    for (size_t i=0; i<n; ++i) {
        auto& seed=event.tracks[i];
        seed.genfitP=TPCKalmanResult::missing;
        if (!seed.fitted) continue;
        auto attempt=[&](double scale) {
            seedScale_[i]=scale;
            bool fitted=false;
            try {
                auto track=MakeTrack(seed,event.clusters,scale);
                pdg_[i]=track.Pdg();
                if (!track.Fit()) return -1;
                fitted=true;
                firstP_[i]=track.ExtrapolateBy(0.).momentum.Mag();
                const auto state=track.ExtrapolateToBeamAxis();
                x_[i]=state.position.X();
                y_[i]=state.position.Y();
                z_[i]=state.position.Z();
                px_[i]=state.momentum.X();
                py_[i]=state.momentum.Y();
                pz_[i]=state.momentum.Z();
                chi2_[i]=track.Chi2();
                ndf_[i]=track.Ndf();
                seed.genfitP=state.momentum.Mag();
                return 1;
            } catch (const std::exception& error) {
                std::cerr<<"GenFit event "<<event.eventID<<", track "<<i
                         <<", seed scale "<<scale<<": "<<error.what()<<'\n';
                return fitted ? -3 : -2;
            }
        };
        status_[i]=initialStatus_[i]=attempt(1.);
        if ((status_[i]==-1 || status_[i]==-2) && std::abs(pdg_[i])==2212 && retryScale_>1.)
            status_[i]=attempt(retryScale_);
        if (status_[i]==1) ++converged;
    }
    return converged;
}
