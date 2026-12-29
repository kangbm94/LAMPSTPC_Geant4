#ifndef LAMPSTPCSD_h
#define LAMPSTPCSD_h

#include "LAMPSTPCHit.hh"
#include "G4VSensitiveDetector.hh"

class LAMPSTPCSD : public G4VSensitiveDetector
{
public:
    static constexpr const char* RawName = "LAMPSTPCCollection";
    static constexpr const char* SmearedRawName = "LAMPSTPCSmearedRawCollection";
    static constexpr const char* SmearedPadName = "LAMPSTPCSmearedPadCollection";

    explicit LAMPSTPCSD(G4String name);
    void Initialize(G4HCofThisEvent*) override;
    G4bool ProcessHits(G4Step*, G4TouchableHistory*) override;
    void EndOfEvent(G4HCofThisEvent*) override;

private:
    G4double zInterval_;
    LAMPSParameterManager::TPCDiffusion diffusion_;
    std::mt19937_64 diffusionRng_;
    G4int rawID_ = -1, padID_ = -1, smearedRawID_ = -1, smearedPadID_ = -1;
    // Geant4 owns the collections and their contents for the current event.
    LAMPSTPCRawHitsCollection *raw_ = nullptr, *smearedRaw_ = nullptr;
    LAMPSTPCHitsCollection *pads_ = nullptr, *smearedPads_ = nullptr;
};
#endif
