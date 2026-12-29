#include "LAMPSTOFSD.hh"
#include "G4HCofThisEvent.hh"
#include "G4Step.hh"
#include "G4Track.hh"

LAMPSTOFSD::LAMPSTOFSD(const G4String& name) : G4VSensitiveDetector(name)
{
    collectionName.insert("LAMPSTOFCollection");
}

void LAMPSTOFSD::Initialize(G4HCofThisEvent* event)
{
    clear();
    if (collectionID_ < 0) collectionID_ = GetCollectionID(0);
    hits_ = new LAMPSTOFHitsCollection(SensitiveDetectorName, collectionName[0]);
    event->AddHitsCollection(collectionID_, hits_);
}

G4bool LAMPSTOFSD::ProcessHits(G4Step* step, G4TouchableHistory*)
{
    const auto* pre = step->GetPreStepPoint();
    const auto* track = step->GetTrack();
    const bool charged = pre->GetCharge() != 0.;
    // A neutral intermediate may carry ancestry, but never contributes energy.
    if (!charged && (!track || track->GetParentID() == 0 || track->GetCurrentStepNumber() != 1))
        return false;

    // The post-step volume can already be the next detector or the world.
    const auto channel = pre->GetTouchable()->GetCopyNumber();
    const auto key = std::make_pair(channel, track->GetTrackID());
    auto it = owners_.find(key);
    if (it == owners_.end()) {
        // Only inherit on the first transport step of a daughter born here.
        // A daughter born upstream can later enter the same bar independently.
        LAMPSTOFHit* owner = nullptr;
        if (track->GetCurrentStepNumber() == 1 && track->GetParentID() > 0) {
            const auto parent = owners_.find({channel, track->GetParentID()});
            if (parent != owners_.end()) owner = parent->second;
        }
        if (!owner) {
            if (!charged) return false;
            // A mother may decay before depositing energy herself.
            pending_.push_back(std::make_unique<LAMPSTOFHit>(channel, *step));
            owner = pending_.back().get();
        }
        it = owners_.emplace(key, owner).first;
    }
    if (!charged || step->GetTotalEnergyDeposit() <= 0.) return false;
    it->second->AddDeposit(*step);
    return true;
}

void LAMPSTOFSD::EndOfEvent(G4HCofThisEvent*)
{
    for (auto& hit : pending_) {
        if (hit->GetEdep() > 0.) hits_->insert(hit.release());
    }
    clear();
}

void LAMPSTOFSD::clear()
{
    owners_.clear();
    pending_.clear();
    hits_ = nullptr; // Geant4 owns the collection and its inserted hits.
}
