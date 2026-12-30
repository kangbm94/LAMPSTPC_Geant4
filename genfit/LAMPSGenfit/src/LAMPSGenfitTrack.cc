#include "LAMPSGenfitTrack.hh"
#include <FieldManager.h>
#include <KalmanFitterRefTrack.h>
#include <MaterialEffects.h>
#include <RKTrackRep.h>
#include <SpacepointMeasurement.h>
#include <Track.h>
#include <TrackPoint.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
LAMPSGenfitTrack::State ReadState(const genfit::StateOnPlane& state)
{
    const auto p=state.getMom(), x=state.getPos();
    if (!std::isfinite(x.Mag2()) || !std::isfinite(p.Mag2()) || p.Mag2()==0.)
        throw std::runtime_error("Invalid GenFit state");
    return {10.*x,p};
}
}

LAMPSGenfitTrack::LAMPSGenfitTrack(const State& seed, int pdg) : seed_(seed), pdg_(pdg)
{
    if (!std::isfinite(seed.position.Mag2()) || !std::isfinite(seed.momentum.Mag2()) ||
        seed.momentum.Mag2()==0. || pdg==0)
        throw std::invalid_argument("Invalid GenFit track seed");
}

LAMPSGenfitTrack::~LAMPSGenfitTrack() = default;
LAMPSGenfitTrack::LAMPSGenfitTrack(LAMPSGenfitTrack&&) noexcept = default;
LAMPSGenfitTrack& LAMPSGenfitTrack::operator=(LAMPSGenfitTrack&&) noexcept = default;

void LAMPSGenfitTrack::AddHit(const LAMPSGenfitHit& hit)
{
    InsertHit(hits_.size(),hit);
}

void LAMPSGenfitTrack::InsertHit(std::size_t before, const LAMPSGenfitHit& hit)
{
    if (before>hits_.size()) throw std::out_of_range("Invalid hit insertion index");
    if (std::any_of(hits_.begin(),hits_.end(),[&](const auto& h) {
            return h.ClusterIndex()==hit.ClusterIndex();
        })) throw std::invalid_argument("Duplicate GenFit cluster index");
    hits_.insert(hits_.begin()+before,hit);
    track_.reset();
}

bool LAMPSGenfitTrack::Fit()
{
    track_.reset();
    if (hits_.size()<3) return false;
    if (!genfit::FieldManager::getInstance()->isInitialized() ||
        !genfit::MaterialEffects::getInstance()->isInitialized())
        throw std::logic_error("Initialize GenfitManager before fitting");
    auto rep=std::make_unique<genfit::RKTrackRep>(pdg_);
    auto candidate=std::make_unique<genfit::Track>(rep.get(),.1*seed_.position,seed_.momentum);
    rep.release(); // Track owns its representation, points and measurements.
    TMatrixDSym seedCov(6);
    // Loose seed prior: 1 cm per coordinate, 20% of |p| per momentum component.
    for (int i=0; i<3; ++i) {
        seedCov(i,i)=1.;
        seedCov(i+3,i+3)=.04*seed_.momentum.Mag2();
    }
    candidate->setCovSeed(seedCov);
    for (const auto& hit : hits_) {
        auto measurement=hit.Measurement();
        auto point=std::make_unique<genfit::TrackPoint>(measurement.get(),candidate.get());
        measurement.release();
        candidate->insertPoint(point.release());
    }
    genfit::KalmanFitterRefTrack fitter;
    fitter.processTrack(candidate.get());
    const auto* status=candidate->getFitStatus();
    if (!status->isFitConverged() || status->getNFailedPoints()!=0 ||
        !std::isfinite(status->getChi2()) || !(status->getNdf()>0.)) return false;
    ReadState(candidate->getFittedState());
    track_=std::move(candidate);
    return true;
}

const genfit::Track& LAMPSGenfitTrack::Fitted() const
{
    if (!track_) throw std::logic_error("GenFit track has no current fit");
    return *track_;
}

double LAMPSGenfitTrack::Chi2() const { return Fitted().getFitStatus()->getChi2(); }
double LAMPSGenfitTrack::Ndf() const { return Fitted().getFitStatus()->getNdf(); }

LAMPSGenfitTrack::State LAMPSGenfitTrack::ExtrapolateBy(double lengthMM, int from) const
{
    if (!std::isfinite(lengthMM)) throw std::invalid_argument("Non-finite extrapolation length");
    if (from< -1 || from>=static_cast<int>(hits_.size())) throw std::out_of_range("Invalid fitted hit");
    genfit::StateOnPlane state(Fitted().getFittedState(from));
    if (lengthMM!=0.) state.extrapolateBy(lengthMM/10.);
    return ReadState(state);
}

LAMPSGenfitTrack::State LAMPSGenfitTrack::ExtrapolateToBeamAxis() const
{
    genfit::StateOnPlane state(Fitted().getFittedState(0));
    // The beam is a line, not a point or a vertex constraint in the fit.
    state.extrapolateToLine(TVector3(0.,0.,0.),TVector3(0.,0.,1.));
    return ReadState(state);
}

LAMPSGenfitTrack::State LAMPSGenfitTrack::ExtrapolateToPoint(const TVector3& approximateMM) const
{
    if (!std::isfinite(approximateMM.Mag2())) throw std::invalid_argument("Non-finite target");
    const auto& track=Fitted();
    const auto target=.1*approximateMM;
    const auto* closest=&track.getFittedState();
    double best=(closest->getPos()-target).Mag2();
    for (unsigned i=1; i<track.getNumPoints(); ++i) {
        const auto& point=track.getFittedState(i);
        const double d2=(point.getPos()-target).Mag2();
        if (d2<best) {
            best=d2;
            closest=&point;
        }
    }
    genfit::StateOnPlane state(*closest);
    if (best>1.e-18) state.extrapolateToPoint(target);
    return ReadState(state);
}
