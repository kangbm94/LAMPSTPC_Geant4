#include "GenfitManager.hh"
#include "TPCParticleID.hh"
#include "TPCAnalysisManager.hh"
#include <ConstField.h>
#include <FieldManager.h>
#include <MaterialEffects.h>
#include <TGeoMaterialInterface.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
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
                               double retryScale, bool ions, bool useTOF, double tofSigmaPs)
{
    if (geometry_ || gGeoManager || genfit::FieldManager::getInstance()->isInitialized() ||
        genfit::MaterialEffects::getInstance()->isInitialized())
        throw std::logic_error("A geometry or GenFit service is already active");
    if (!std::filesystem::is_regular_file(file))
        throw std::invalid_argument("Missing GenFit geometry: "+file.string());
    if (!std::isfinite(bz) || bz==0. || !std::isfinite(fit.readoutZ) ||
        !std::isfinite(fit.resolution) || fit.resolution<=0.)
        throw std::invalid_argument("Invalid GenFit field or resolution");
    if (!std::isfinite(fit.dEdxScale) || fit.dEdxScale<=0.)
        throw std::invalid_argument("DEdxScale must be finite and positive");
    if (!(tofSigmaPs>=0.) || !std::isfinite(tofSigmaPs))
        throw std::invalid_argument("Expected a nonnegative finite TOF resolution");
    useTOF_=useTOF;
    tofSigmaPs_=tofSigmaPs;
    if (absPdg) TPCParticleID::Lookup(absPdg);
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
    // Register once on the writer thread, before any RKTrackRep can dereference
    // these entries. ROOT stores charge in thirds of the elementary charge.
    auto* db=TDatabasePDG::Instance();
    for (const auto& h:TPCParticleID::Species()) {
        if (!h.IsIon()) continue;
        for (int sign:{1,-1}) {
            const int code=sign*h.absPdg;
            auto* part=db->GetParticle(code);
            if (!part) {
                const std::string name=(sign<0 ? std::string("anti-") : std::string())+h.name;
                part=db->AddParticle(name.c_str(),name.c_str(),h.massGeV,true,0.,
                                     3*sign*h.z,"Ion",code);
            }
            if (!part || part->Charge()!=3*sign*h.z || std::abs(part->Mass()-h.massGeV)>1.e-4)
                throw std::runtime_error("Incompatible ROOT ion entry "+std::to_string(code));
        }
    }
    ions_=ions;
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
    const auto candidates=TPCParticleID::Candidates(t.dEdx,t.HelixRigidity(bz_),
                                                    t.ChargeSign(bz_),absPdg_,ions_,fit_.dEdxScale);
    return BuildTrack(t,clusters,candidates.front(),seedScale);
}

LAMPSGenfitTrack GenfitManager::BuildTrack(const TPCHelixTrack& t,
                                           const std::vector<TPCHitCluster>& clusters,
                                           const TPCParticleID& hypothesis,double seedScale) const
{
    if (!field_) throw std::logic_error("Initialize GenfitManager first");
    if (!t.fitted || !(t.helix_r>0.) || std::abs(t.sense)!=1)
        throw std::invalid_argument("GenFit requires a fitted helix");
    const double p=seedScale*hypothesis.z*t.HelixRigidity(bz_);
    LAMPSGenfitTrack result({t.PositionAt(0.),p*t.DirectionAt(0.)},
                             t.ChargeSign(bz_)*hypothesis.absPdg);
    for (int index : t.clusterIndices) result.AddHit(MakeHit(clusters.at(index),index,t));
    return result;
}

void GenfitManager::Bind(TTree& tree)
{
    tree.Branch("genfitStatus",&status_);
    tree.Branch("genfitInitialStatus",&initialStatus_);
    tree.Branch("genfitSeedScale",&seedScale_);
    tree.Branch("genfitFirstP",&firstP_);
    tree.Branch("genfitUsedTOF",&usedTOF_);
    tree.Branch("genfitPidPdg",&pidPdg_);
    tree.Branch("genfitPdg",&pdg_);
    tree.Branch("genfitCharge",&charge_);
    tree.Branch("genfitTrialOffset",&trialOffsets_);
    tree.Branch("genfitTrialPdg",&trialPdg_);
    tree.Branch("genfitTrialStatus",&trialStatus_);
    tree.Branch("genfitTrialScore",&trialScore_);
    tree.Branch("genfitTrialChi2Ndf",&trialChi2Ndf_);
    tree.Branch("genfitTrialSeedScale",&trialScale_);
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
    usedTOF_.assign(n,0);
    pidPdg_.assign(n,0);
    std::vector<tpc_performance::TOFResult> matches;
    if (useTOF_ && !absPdg_ && !event.tofHits.empty())
        matches=tpc_performance::TOFMatcher::Match(event.tracks,event.tofHits,event.eventID,tofSigmaPs_);
    status_.assign(n,0);
    pdg_.assign(n,0);
    initialStatus_.assign(n,0);
    for (auto* values : {&seedScale_,&firstP_,&x_,&y_,&z_,&px_,&py_,&pz_,&chi2_,&ndf_})
        values->assign(n,std::numeric_limits<double>::quiet_NaN());
    charge_.assign(n,0);
    trialOffsets_.assign(n+1,0);
    trialPdg_.clear();
    trialStatus_.clear();
    trialScore_.clear();
    trialChi2Ndf_.clear();
    trialScale_.clear();
    struct Trial {
        int pdg=0, charge=0, status=0, initial=0;
        double scale=1., firstP=NAN, chi2=NAN, ndf=NAN, score=NAN;
        LAMPSGenfitTrack::State axis;
    };
    std::size_t converged=0;
    for (size_t i=0; i<n; ++i) {
        auto& seed=event.tracks[i];
        seed.genfitP=TPCKalmanResult::missing;
        seed.genfitCharge=0;
        trialOffsets_[i+1]=trialOffsets_[i];
        if (!seed.fitted) continue;
        const int sign=seed.ChargeSign(bz_);
        const double rigidity=seed.HelixRigidity(bz_);
        TPCPIDTiming tof;
        if (!matches.empty() && seed.dEdx>0. && std::isfinite(seed.dEdx)) {
            tof={matches[i].path,matches[i].time,tofSigmaPs_};
            usedTOF_[i]=tof.Valid();
        }
        const auto hypotheses=TPCParticleID::Candidates(seed.dEdx,rigidity,sign,absPdg_,ions_,fit_.dEdxScale,tof);
        pidPdg_[i]=sign*hypotheses.front().absPdg;
        Trial best;
        for (const auto& h:hypotheses) {
            Trial trial;
            trial.pdg=sign*h.absPdg;
            trial.charge=sign*h.z;
            auto attempt=[&](double scale) {
                trial.scale=scale;
                bool fitted=false;
                try {
                    auto track=BuildTrack(seed,event.clusters,h,scale);
                    if (!track.Fit()) return -1;
                    fitted=true;
                    trial.chi2=track.Chi2();
                    trial.ndf=track.Ndf();
                    trial.firstP=track.ExtrapolateBy(0.).momentum.Mag();
                    trial.axis=track.ExtrapolateToBeamAxis();
                    return 1;
                } catch (const std::exception& error) {
                    std::cerr<<"GenFit event "<<event.eventID<<", track "<<i<<", PDG "
                             <<trial.pdg<<", seed scale "<<scale<<": "<<error.what()<<'\n';
                    return fitted ? -3 : -2;
                }
            };
            trial.status=trial.initial=attempt(1.);
            if ((trial.status==-1 || trial.status==-2) && h.absPdg!=211 && retryScale_>1.)
                trial.status=attempt(retryScale_);
            const double reduced=trial.ndf>0. ? trial.chi2/trial.ndf : NAN;
            if (trial.status==1) {
                // Compare the same hits and the original rigidity for every hypothesis.
                // This ranking is a heuristic, not a calibrated fit probability.
                trial.score=reduced+h.Score(seed.dEdx,rigidity,fit_.dEdxScale,tof);
            }
            trialPdg_.push_back(trial.pdg);
            trialStatus_.push_back(trial.status);
            trialScore_.push_back(trial.score);
            trialChi2Ndf_.push_back(reduced);
            trialScale_.push_back(trial.scale);
            // In the absence of any successful fit keep the nearest PID band.
            if (!best.status || (trial.status==1 && (best.status!=1 || trial.score<best.score)))
                best=trial;
        }
        trialOffsets_[i+1]=trialPdg_.size();
        pdg_[i]=best.pdg;
        seed.genfitCharge=charge_[i]=best.charge;
        initialStatus_[i]=best.initial;
        status_[i]=best.status;
        seedScale_[i]=best.scale;
        firstP_[i]=best.firstP;
        if (best.status!=1) continue;
        const auto& state=best.axis;
        x_[i]=state.position.X();
        y_[i]=state.position.Y();
        z_[i]=state.position.Z();
        px_[i]=state.momentum.X();
        py_[i]=state.momentum.Y();
        pz_[i]=state.momentum.Z();
        chi2_[i]=best.chi2;
        ndf_[i]=best.ndf;
        seed.genfitP=state.momentum.Mag();
        ++converged;
    }
    return converged;
}
