#ifndef LAMPS_BTOF_FRAME_API_HH
#define LAMPS_BTOF_FRAME_API_HH

#include "G4SystemOfUnits.hh"
#include "G4Transform3D.hh"
#include "globals.hh"
#include <array>

class G4LogicalVolume;
class G4Material;
class G4VSolid;

namespace BTOFFrame {
// Origin at the bar midpoint, with the opening toward -Y.
// Estimated from the part hole patterns. Z is relative to the bar midpoint.
// Replace these values with assembly coordinates when available.
struct Layout {
  G4double upZ = -695.6*mm;       // DWG 93.8
  G4double middle1Z = -250*mm;    // DWG 534.4
  G4double middle2Z = 250.*mm;   // DWG 1034.4
  G4double downZ = 690.6*mm;       // DWG 1480
  G4double barRadius = 738.*mm;   // local y=7,22 align with R=727.5,742.5
  G4bool webOut = true;
  G4double middleEndOffset = 5.*mm;
  G4double downEndOffset = 10.*mm;
};

struct Volumes { G4LogicalVolume *up, *middle, *down, *bar; };
struct Solids { G4VSolid *up, *middle, *down, *bar; };

G4VSolid* MakeUpRing(const G4String& name="BToF_Up");
G4VSolid* MakeMiddleRing(const G4String& name="BToF_Middle", G4double endOffset=5.*mm);
G4VSolid* MakeDownRing(const G4String& name="BToF_Down", G4double endOffset=10.*mm);
G4VSolid* MakeBar(const G4String& name="BToF_Bar");
Solids MakeSolids(const G4String& prefix="BToF");
G4Transform3D BarTransform(unsigned index, G4double radius, G4double z, bool webOut=true);

Volumes Place(G4LogicalVolume* mother, G4Material* ringMaterial, G4Material* barMaterial,
              const Layout& cfg, const G4Transform3D& frameToMother=G4Transform3D(),
              G4bool checkOverlaps=false, const G4String& prefix="BToF");
} // namespace BTOFFrame

#endif
