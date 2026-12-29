#ifndef LAMPSTOFHit_h
#define LAMPSTOFHit_h

#include "G4THitsCollection.hh"
#include "G4ThreeVector.hh"
#include "G4VHit.hh"

class G4Step;

// One charged track family in one scintillator bar in one event.
class LAMPSTOFHit : public G4VHit
{
public:
    static constexpr G4int SegmentsPerDetector = 48;
    LAMPSTOFHit(G4int channel, const G4Step& first);
    void AddDeposit(const G4Step& step);
    void Draw() override;

    G4int GetDetectorID() const { return channel_ / SegmentsPerDetector; } // 0 barrel, 1 forward
    G4int GetSegmentID() const { return channel_ % SegmentsPerDetector; }
    G4int GetTrackNo() const { return trackID_; }
    G4int GetPartID() const { return pdg_; }
    G4double GetCharge() const { return charge_; }
    const G4ThreeVector& GetMom() const { return momentum_; }
    G4double GetPath() const { return path_; }
    G4double GetEdep() const { return edep_; }
    G4double GetGlobalTime() const { return time_; }
    const G4ThreeVector& GetPos() const { return position_; }
    G4int GetNSteps() const { return steps_; }
    G4int GetNDaughterSteps() const { return daughterSteps_; }

private:
    // Preserve the mother's identity and kinematics at its first step in this bar.
    G4int channel_, trackID_, pdg_;
    G4double charge_, path_;
    G4ThreeVector momentum_;

    G4double edep_ = 0., time_ = 0.;
    G4ThreeVector position_;
    G4int steps_ = 0, daughterSteps_ = 0;
};

using LAMPSTOFHitsCollection = G4THitsCollection<LAMPSTOFHit>;
#endif
