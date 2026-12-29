#ifndef LAMPSTOF_h
#define LAMPSTOF_h

#include "globals.hh"
#include "BTOFFrame.hh"
#include "FTOFFrame.hh"

class G4LogicalVolume;
class G4Material;

class LAMPSTOF
{
public:
    void Construct(G4LogicalVolume* mother, G4bool checkOverlaps);
    void ConstructSD() const;

private:
    void ConstructBTOF(G4LogicalVolume* mother, G4Material* scintillator, G4bool checkOverlaps);
    void ConstructFTOF(G4LogicalVolume* mother, G4Material* scintillator, G4bool checkOverlaps);
    
    void ConstructBTOFFrame(G4LogicalVolume* mother, G4Material* material, G4bool checkOverlaps);
    void ConstructFTOFFrame(G4LogicalVolume* mother, G4Material* material, G4bool checkOverlaps);

    void ConstructSolonoid(G4LogicalVolume* mother, G4Material* material, G4bool checkOverlaps);//construct the solenoid inner cover
    G4LogicalVolume* fBTOFLogical = nullptr;
    G4LogicalVolume* fFTOFLogical = nullptr;
    G4LogicalVolume* fFTOFCutLogical = nullptr;
    BTOFFrame::Volumes fBTOFFrameLogical{};
    FTOFFrame::Volumes fFTOFFrameLogical{};
};

#endif
