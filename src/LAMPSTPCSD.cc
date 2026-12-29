#include "LAMPSTPCSD.hh"
#include "LAMPSParameterManager.hh"

#include "Randomize.hh"
#include "G4Event.hh"
#include "G4HCofThisEvent.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"

LAMPSTPCSD::LAMPSTPCSD(G4String name)
    : G4VSensitiveDetector(name), zInterval_(gParamManager.GEOM.TPCClusterZInterval() * mm),
      diffusion_(gParamManager.GEOM.Diffusion())
{
    // Derive a reproducible stream without consuming transport random numbers.
    const auto state = G4Random::getTheEngine()->put();
    std::seed_seq seed(state.begin(), state.end());
    diffusionRng_.seed(seed);

    collectionName.insert(RawName);
    collectionName.insert(LAMPSTPCHit::CollectionName);
    collectionName.insert(SmearedRawName);
    collectionName.insert(SmearedPadName);
}

void LAMPSTPCSD::Initialize(G4HCofThisEvent* event)
{
    if (rawID_ < 0) rawID_ = GetCollectionID(0);
    if (padID_ < 0) padID_ = GetCollectionID(1);
    if (smearedRawID_ < 0) smearedRawID_ = GetCollectionID(2);
    if (smearedPadID_ < 0) smearedPadID_ = GetCollectionID(3);
    raw_ = new LAMPSTPCRawHitsCollection(SensitiveDetectorName, collectionName[0]);
    pads_ = new LAMPSTPCHitsCollection(SensitiveDetectorName, collectionName[1]);
    event->AddHitsCollection(rawID_, raw_);
    event->AddHitsCollection(padID_, pads_);
    smearedRaw_ = new LAMPSTPCRawHitsCollection(SensitiveDetectorName, collectionName[2]);
    smearedPads_ = new LAMPSTPCHitsCollection(SensitiveDetectorName, collectionName[3]);
    event->AddHitsCollection(smearedRawID_, smearedRaw_);
    event->AddHitsCollection(smearedPadID_, smearedPads_);
}

G4bool LAMPSTPCSD::ProcessHits(G4Step* step, G4TouchableHistory*)
{
    const auto* pre = step->GetPreStepPoint();
    if (pre->GetCharge() == 0.) return false;

    const auto* track = step->GetTrack();
    const auto* post = step->GetPostStepPoint();
    auto* hit = new LAMPSTPCRawHit;
    // Preserve the physical layer copy number independently of the pad lookup.
    hit->SetSegmentID(pre->GetTouchable()->GetCopyNumber());
    hit->SetEng(track->GetKineticEnergy() / eV);
    hit->SetEdep(step->GetTotalEnergyDeposit());
    // The TPC axes and origin coincide with the world in DetectorConstruction.
    hit->SetPos(post->GetPosition());
    hit->SetMom(post->GetMomentum());
    hit->SetTrackNo(track->GetTrackID());
    hit->SetGlobalTime(track->GetGlobalTime());
    hit->SetLocalTime(track->GetLocalTime());
    hit->SetVelocity(track->GetVelocity());
    hit->SetPath(track->GetTrackLength());
    hit->SetPartID(track->GetDefinition()->GetPDGEncoding());
    hit->SetEvtNo(G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID());
    raw_->insert(hit);
    return true;
}

void LAMPSTPCSD::EndOfEvent(G4HCofThisEvent*)
{
    LAMPSTPCHit::Cluster(*raw_, zInterval_, *pads_);
    if (diffusion_.UsesElectrons()) {
        LAMPSTPCRawHitsCollection electrons;
        for (std::size_t i = 0; i < raw_->entries(); ++i) {
            auto centroid = (*raw_)[i]->ScatterElectrons(
                diffusion_, diffusionRng_, i, smearedRaw_->entries(), electrons);
            if (centroid) smearedRaw_->insert(centroid.release());
        }
        LAMPSTPCHit::Cluster(electrons, zInterval_, *smearedPads_, diffusion_.electronThreshold);
    } else {
        for (const auto* hit : *raw_->GetVector())
            smearedRaw_->insert(hit->Smear(diffusion_, diffusionRng_).release());
        LAMPSTPCHit::Cluster(*smearedRaw_, zInterval_, *smearedPads_);
    }
    raw_ = smearedRaw_ = nullptr;
    pads_ = smearedPads_ = nullptr;
}
