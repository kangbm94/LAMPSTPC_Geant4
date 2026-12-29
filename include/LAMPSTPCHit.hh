#ifndef LAMPSTPCHit_h
#define LAMPSTPCHit_h

#include "LAMPSTPCRawHit.hh"
#include <map>
#include <vector>

class LAMPSTPCHit;
using LAMPSTPCHitsCollection = G4THitsCollection<LAMPSTPCHit>;

// One readout sample. The pad identifies the transverse position.
class LAMPSTPCHit final : public G4VHit
{
public:
    static constexpr const char* CollectionName = "LAMPSTPCHitCollection";
    static void Cluster(const LAMPSTPCRawHitsCollection& raw, G4double zInterval,
                        LAMPSTPCHitsCollection& output, G4int minElectrons = 0);

    G4int GetSectorID() const { return sectorID_; }
    G4int GetSectionID() const { return sectorID_; }
    G4int GetLayerID() const { return layerID_; }
    G4int GetRowID() const { return rowID_; }
    G4int GetPadID() const { return padID_; }
    G4ThreeVector GetPos() const; // Pad polygon centroid in XY, energy-weighted Z
    G4double GetZ() const { return z_; }
    G4double GetEdep() const { return edep_; }
    // In electron mode one raw centroid can contribute to several pad hits.
    struct Contribution {
        G4int centroidIndex, electrons;
        G4double meanZ;
    };
    const std::vector<Contribution>& GetContributions() const { return contributions_; }
    G4int GetNRawHits() const {
        return contributions_.empty() ? count_ : static_cast<G4int>(contributions_.size());
    }
    G4int GetNElectrons() const { return contributions_.empty() ? 0 : count_; }
    // Depositing Geant4 track ID -> electrons collected in this pad/Z sample.
    using ElectronOwners = std::map<G4int, G4int>;
    const ElectronOwners& GetElectronOwners() const { return electronOwners_; }

private:
    LAMPSTPCHit(const LAMPSTPCRawHit& first, G4double z, G4double edep, G4int count);
    G4int sectorID_, layerID_, rowID_, padID_;
    G4double z_, edep_;
    G4int count_;
    std::vector<Contribution> contributions_;
    ElectronOwners electronOwners_;
};

#endif
