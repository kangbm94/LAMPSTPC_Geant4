#ifndef LAMPSTPC_h
#define LAMPSTPC_h

#include "globals.hh"
#include <vector>

class G4LogicalVolume;

class LAMPSTPC
{
public:
    void Construct(G4LogicalVolume* mother, G4bool checkOverlaps);
    void ConstructSD() const;

private:
    G4LogicalVolume* BuildActiveVolume();
    G4LogicalVolume* BuildPadLayers(int layer);
    void ConstructFieldCage(G4LogicalVolume* mother, G4bool checkOverlaps);
    G4LogicalVolume* BuildFieldCageOuter();
    G4LogicalVolume* BuildFieldCageInner();
    G4LogicalVolume* fActiveVolume = nullptr;
    G4LogicalVolume* fFieldCageOuter = nullptr;
    G4LogicalVolume* fFieldCageInner = nullptr;
    G4LogicalVolume* fFieldCageTop = nullptr;
    G4LogicalVolume* fFieldCageBottom = nullptr;
    std::vector<G4LogicalVolume*> fPadLayers;
};

#endif
