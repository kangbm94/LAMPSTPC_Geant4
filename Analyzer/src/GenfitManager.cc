#include "GenfitManager.hh"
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
                               const std::string& covariance, TPCFitOptions fit, int absPdg)
{
    if (geometry_ || gGeoManager || genfit::FieldManager::getInstance()->isInitialized() ||
        genfit::MaterialEffects::getInstance()->isInitialized())
        throw std::logic_error("A geometry or GenFit service is already active");
    if (!std::filesystem::is_regular_file(file))
        throw std::invalid_argument("Missing GenFit geometry: "+file.string());
    if (!std::isfinite(bz) || bz==0. || !std::isfinite(fit.readoutZ) ||
        !std::isfinite(fit.resolution) || fit.resolution<=0.)
        throw std::invalid_argument("Invalid GenFit field or resolution");
    if (absPdg!=211 && absPdg!=2212)
        throw std::invalid_argument("GenfitAbsPdg must be 211 or 2212");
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
                                         const std::vector<TPCHitCluster>& clusters) const
{
    if (!field_) throw std::logic_error("Initialize GenfitManager first");
    if (!t.fitted || !(t.helix_r>0.) || std::abs(t.sense)!=1)
        throw std::invalid_argument("GenFit requires a fitted helix");
    // Always seed from the helix, independently of the optional P20 correction.
    LAMPSGenfitTrack result({t.PositionAt(0.),t.HelixMomentum(bz_)*t.DirectionAt(0.)},
                             t.ChargeSign(bz_)*absPdg_);
    for (int index : t.clusterIndices) result.AddHit(MakeHit(clusters.at(index),index,t));
    return result;
}

void GenfitManager::Bind(TTree& tree)
{
    tree.Branch("genfitStatus",&status_);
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
    for (auto* values : {&x_,&y_,&z_,&px_,&py_,&pz_,&chi2_,&ndf_})
        values->assign(n,std::numeric_limits<double>::quiet_NaN());
    std::size_t converged=0;
    for (size_t i=0; i<n; ++i) {
        auto& seed=event.tracks[i];
        seed.genfitP=TPCKalmanResult::missing;
        if (!seed.fitted) continue;
        try {
            auto track=MakeTrack(seed,event.clusters);
            pdg_[i]=track.Pdg();
            if (!track.Fit()) {
                status_[i]=-1;
                continue;
            }
            const auto state=track.ExtrapolateBy(0.);
            x_[i]=state.position.X();
            y_[i]=state.position.Y();
            z_[i]=state.position.Z();
            px_[i]=state.momentum.X();
            py_[i]=state.momentum.Y();
            pz_[i]=state.momentum.Z();
            chi2_[i]=track.Chi2();
            ndf_[i]=track.Ndf();
            seed.genfitP=state.momentum.Mag();
            status_[i]=1;
            ++converged;
        } catch (const std::exception& error) {
            status_[i]=-2;
            std::cerr<<"GenFit event "<<event.eventID<<", track "<<i<<": "<<error.what()<<'\n';
        }
    }
    return converged;
}
