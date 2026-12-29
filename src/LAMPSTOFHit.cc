#include "LAMPSTOFHit.hh"
#include "G4Circle.hh"
#include "G4Colour.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4VVisManager.hh"
#include "G4VisAttributes.hh"

LAMPSTOFHit::LAMPSTOFHit(G4int channel, const G4Step& first)
    : channel_(channel), trackID_(first.GetTrack()->GetTrackID()),
      pdg_(first.GetTrack()->GetDefinition()->GetPDGEncoding()),
      charge_(first.GetPreStepPoint()->GetCharge()),
      path_(first.GetTrack()->GetTrackLength() - first.GetStepLength()),
      momentum_(first.GetPreStepPoint()->GetMomentum())
{}

void LAMPSTOFHit::AddDeposit(const G4Step& step)
{
    const auto* pre = step.GetPreStepPoint();
    const auto* post = step.GetPostStepPoint();
    const auto energy = step.GetTotalEnergyDeposit();
    if (pre->GetCharge() == 0. || energy <= 0.) return;

    // Approximate each continuous deposit by its space-time midpoint.
    const auto time = 0.5 * (pre->GetGlobalTime() + post->GetGlobalTime());
    const auto position = 0.5 * (pre->GetPosition() + post->GetPosition());
    edep_ += energy;
    const auto fraction = energy / edep_;
    time_ += fraction * (time - time_);
    position_ += fraction * (position - position_);
    ++steps_;
    if (step.GetTrack()->GetTrackID() != trackID_) ++daughterSteps_;
}

void LAMPSTOFHit::Draw()
{
    if (auto* manager = G4VVisManager::GetConcreteInstance()) {
        G4Circle circle(position_);
        circle.SetScreenSize(3.);
        circle.SetFillStyle(G4Circle::filled);
        circle.SetVisAttributes(G4VisAttributes(G4Colour(0.5, 0., 0.5)));
        manager->Draw(circle);
    }
}
