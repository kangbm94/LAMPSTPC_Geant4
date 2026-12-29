#ifndef LAMPS_FTOF_FRAME_API_HH
#define LAMPS_FTOF_FRAME_API_HH

#include "G4SystemOfUnits.hh"
#include "G4Transform3D.hh"
#include "globals.hh"
#include <array>

class G4LogicalVolume;
class G4Material;
class G4VSolid;

namespace FTOFFrame {
// Counterclockwise from the right end of the reduced-radius bottom sector.
// The angular intervals are 45,45,45,37.5,45,45,45,52.5 degrees.
constexpr std::array<double,8> phiDeg = {
  -63.75,-18.75,26.25,71.25,108.75,153.75,198.75,243.75
};
constexpr double smallZ = -146.*mm;
struct Solids { G4VSolid *outer, *inner, *inner2, *ladder; };
struct Volumes { G4LogicalVolume *outer, *inner, *inner2, *ladder; };

G4VSolid* MakeOuterRing(const G4String& name="FToF_Outer");
G4VSolid* MakeInnerRing(const G4String& name="FToF_Inner");
G4VSolid* MakeInnerRing2(const G4String& name="FToF_Inner2");
G4VSolid* MakeLadder(const G4String& name="FToF_Ladder");
G4Transform3D LadderTransform(unsigned index);
Solids MakeSolids(const G4String& prefix="FToF");

// Origin at the outer ring. The smaller inner ring is on the -Z side.
Volumes Place(G4LogicalVolume* mother, G4Material* rings, G4Material* ladders,
              const G4Transform3D& frameToMother=G4Transform3D(),
              G4bool checkOverlaps=false, const G4String& prefix="FToF");
void SetDisplayColors(const Volumes& volumes);
} // namespace FTOFFrame

#endif
