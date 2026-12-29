#ifndef LAMPS_TOF_FRAME_UNION_HH
#define LAMPS_TOF_FRAME_UNION_HH

#include "G4Transform3D.hh"
#include "G4VSolid.hh"
#include "G4Version.hh"

#if G4VERSION_NUMBER >= 1040
#include "G4MultiUnion.hh"
#else
#include "G4DisplacedSolid.hh"
#include "G4UnionSolid.hh"
#endif

// Geant4 10.3 without USolids defines G4MultiUnion as void. In that build
// combine the same operands with the same local transforms as binary unions.
class TOFFrameUnion {
public:
    explicit TOFFrameUnion(const G4String& name)
#if G4VERSION_NUMBER >= 1040
        : solid(new G4MultiUnion(name)) {}
#else
        : name_(name) {}
#endif

    void AddNode(G4VSolid& part, const G4Transform3D& transform)
    {
#if G4VERSION_NUMBER >= 1040
        solid->AddNode(part, transform);
#else
        if (solid) solid = new G4UnionSolid(name_, solid, &part, transform);
        else solid = new G4DisplacedSolid(name_, &part, transform);
#endif
    }

    G4VSolid* Finish(bool accurateSafety = false)
    {
#if G4VERSION_NUMBER >= 1040
        if (accurateSafety) solid->SetAccurateSafety(true);
        solid->Voxelize();
#else
        (void)accurateSafety;
#endif
        return solid;
    }

private:
#if G4VERSION_NUMBER >= 1040
    G4MultiUnion* solid;
#else
    G4String name_;
    G4VSolid* solid = nullptr;
#endif
};

#endif
