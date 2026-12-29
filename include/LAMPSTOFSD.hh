#ifndef LAMPSTOFSD_h
#define LAMPSTOFSD_h

#include "LAMPSTOFHit.hh"
#include "G4VSensitiveDetector.hh"
#include <map>
#include <memory>
#include <vector>

class LAMPSTOFSD : public G4VSensitiveDetector
{
public:
    explicit LAMPSTOFSD(const G4String& name);
    void Initialize(G4HCofThisEvent*) override;
    G4bool ProcessHits(G4Step*, G4TouchableHistory*) override;
    void EndOfEvent(G4HCofThisEvent*) override;
    void clear() override;

private:
    G4int collectionID_ = -1;
    LAMPSTOFHitsCollection* hits_ = nullptr;
    // (physical channel, track ID) -> charged ancestor in this bar.
    std::map<std::pair<G4int, G4int>, LAMPSTOFHit*> owners_;
    std::vector<std::unique_ptr<LAMPSTOFHit>> pending_;
};

#endif
