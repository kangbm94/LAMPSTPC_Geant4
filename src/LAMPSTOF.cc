#include "LAMPSTOF.hh"
#include "LAMPSTOFSD.hh"

#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4Colour.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4RotationMatrix.hh"
#include "G4SDManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Transform3D.hh"
#include "G4Trd.hh"
#include "G4UnionSolid.hh"
#include "G4VisAttributes.hh"

#include <cmath>
#include <string>

namespace {
    constexpr G4int nSegments = LAMPSTOFHit::SegmentsPerDetector;
    const G4double pitch = 360. * deg / nSegments;
    const G4double btofZ = 0. * mm;
    const G4double ftofZ = btofZ + 754.6 * mm;
    const G4double ftofGap = 7. * mm;
    const G4double ftofThickness = 5. * mm;

    // Provisional installation coordinates. Keep the frame layouts rigid.
    const G4double btofFrameZ = btofZ;  // midpoint of the 2 m bars
    // The small ring extends 156 mm upstream of the outer ring center.
    // Leave 1 mm between that face and the downstream scintillator face.
    const G4double ftofFrameZ = ftofZ + (ftofGap + ftofThickness) / 2
                               - FTOFFrame::smallZ + 10. * mm + 1. * mm;
    const G4double solenoidLength = 3000. * mm;
    const G4double solenoidInnerRadius = 805. * mm ;
    const G4double solenoidOuterRadius = solenoidInnerRadius + 5. * mm;



    const G4VisAttributes blue(G4Colour(0., 0., 1.));
    const G4VisAttributes green(G4Colour(0., 1., 0.));
    const G4VisAttributes white(G4Colour(1., 1., 1.));

    G4double SegmentAngle(G4int segment){
        // Segment zero is four pitches from the negative Y axis.
        return (segment + 4) * pitch;
    }

    G4ThreeVector SegmentPosition(G4double radius, G4double angle, G4double z){
        return {radius * std::sin(angle), -radius * std::cos(angle), z};
    }
}

void LAMPSTOF::Construct(G4LogicalVolume* mother, G4bool checkOverlaps){
    auto* scintillator = G4Material::GetMaterial("G4_PLASTIC_SC_VINYLTOLUENE");
    ConstructBTOF(mother, scintillator, checkOverlaps);
    ConstructFTOF(mother, scintillator, checkOverlaps);

    // The frame drawings supply geometry only. Use aluminium for the supports.
    auto* frameMaterial = G4NistManager::Instance()->FindOrBuildMaterial("G4_Al");
    auto* solenoidMaterial = G4NistManager::Instance()->FindOrBuildMaterial("G4_Al");
    ConstructBTOFFrame(mother, frameMaterial, checkOverlaps);
    ConstructFTOFFrame(mother, frameMaterial, checkOverlaps);
    ConstructSolonoid(mother, solenoidMaterial, checkOverlaps);

    fBTOFLogical->SetVisAttributes(blue);
    fFTOFLogical->SetVisAttributes(blue);
    fFTOFCutLogical->SetVisAttributes(blue);
}

void LAMPSTOF::ConstructBTOF(G4LogicalVolume* mother, G4Material* scintillator, G4bool checkOverlaps){
    const auto length = 1500. * mm;
    const auto width = 90. * mm;
    const auto thickness = 10. * mm;
    const auto guideLength = 150. * mm;
    const auto guideWidth = 45. * mm;
    const auto radius = 707. * mm; // Preserve the original integer division 1415/2.
    const auto bodyHalfLength = 0.5 * length - guideLength;
    const auto guideOffset = bodyHalfLength + 0.5 * guideLength;

    auto* body = new G4Box("BTOFBody", width / 2, thickness / 2, bodyHalfLength);
    auto* guide = new G4Trd("BTOFGuide", width / 2, guideWidth / 2,
                            thickness / 2, thickness / 2, guideLength / 2);
    auto* withGuide = new G4UnionSolid("BTOFTemp", body, guide, nullptr,
                                       G4ThreeVector(0, 0, guideOffset));
    G4RotationMatrix mirror;
    mirror.rotateY(180. * deg);
    auto* barSolid = new G4UnionSolid("BTOFSolid", withGuide, guide, &mirror,
                                     G4ThreeVector(0, 0, -guideOffset));
    fBTOFLogical = new G4LogicalVolume(barSolid, scintillator, "BTOFLogical");

    for (G4int i = 0; i < nSegments; ++i) {
        if (i == 41 || i == 42 || i == 46 || i == 47) continue;
        const auto angle = SegmentAngle(i);
        const auto position = SegmentPosition(radius, angle, btofZ);
        new G4PVPlacement(G4Translate3D(position) * G4RotateZ3D(angle), fBTOFLogical,
                          "BTOFSegment" + std::to_string(i), mother, false, i, checkOverlaps);
    }
}

void LAMPSTOF::ConstructFTOF(G4LogicalVolume* mother, G4Material* scintillator, G4bool checkOverlaps){
    const auto length = 500. * mm;
    const auto cutLength = 450. * mm;
    const auto innerWidth = 24. * mm;
    const auto outerWidth = 90. * mm;
    const auto cutOuterWidth = 83.4 * mm;
    const auto thickness = ftofThickness;
    const auto outerRadius = 1364.9 / 2 * mm;

    auto* barSolid = new G4Trd("FTOFGuide", innerWidth / 2, outerWidth / 2,
                               thickness / 2, thickness / 2, length / 2);
    auto* cutBar = new G4Trd("FTOFGuide", innerWidth / 2, cutOuterWidth / 2,
                             thickness / 2, thickness / 2, cutLength / 2);
    fFTOFLogical = new G4LogicalVolume(barSolid, scintillator, "FTOFLogical");
    fFTOFCutLogical = new G4LogicalVolume(cutBar, scintillator, "FTOFCutLogical");

    // Shortened segments share the inner edge of the full-length bars.
    const auto innerRadius = outerRadius - length;
    for (G4int i = 0; i < nSegments; ++i) {
        const bool cut = i >= 41;
        auto* logical = cut ? fFTOFCutLogical : fFTOFLogical;
        const auto radius = innerRadius + (cut ? cutLength : length) / 2;
        const auto z = ftofZ + (i % 2 == 0 ? ftofGap / 2 : -ftofGap / 2);
        const auto angle = SegmentAngle(i);
        const auto position = SegmentPosition(radius, angle, z);
        const auto rotation = G4RotateX3D(90. * deg) * G4RotateY3D(angle);
        new G4PVPlacement(G4Translate3D(position) * rotation, logical,
                          "FTOFSegment" + std::to_string(i), mother, false, nSegments + i, checkOverlaps);
    }
}

void LAMPSTOF::ConstructBTOFFrame(G4LogicalVolume* mother, G4Material* material,
                                 G4bool checkOverlaps)
{
    fBTOFFrameLogical = BTOFFrame::Place(mother, material, material, BTOFFrame::Layout{},
                                         G4TranslateZ3D(btofFrameZ), checkOverlaps);
    fBTOFFrameLogical.up->SetVisAttributes(green);
    fBTOFFrameLogical.middle->SetVisAttributes(green);
    fBTOFFrameLogical.down->SetVisAttributes(green);
    fBTOFFrameLogical.bar->SetVisAttributes(green);
}

void LAMPSTOF::ConstructFTOFFrame(G4LogicalVolume* mother, G4Material* material,
                                 G4bool checkOverlaps)
{
    fFTOFFrameLogical = FTOFFrame::Place(mother, material, material,
                                         G4TranslateZ3D(ftofFrameZ), checkOverlaps);
    fFTOFFrameLogical.outer->SetVisAttributes(green);
    fFTOFFrameLogical.inner->SetVisAttributes(green);
    fFTOFFrameLogical.inner2->SetVisAttributes(green);
    fFTOFFrameLogical.ladder->SetVisAttributes(green);
}

void LAMPSTOF::ConstructSolonoid(G4LogicalVolume* mother, G4Material* material,
                                 G4bool checkOverlaps)
{
    auto* solenoidSolid = new G4Tubs("Solenoid", solenoidInnerRadius, solenoidOuterRadius,
                                     solenoidLength / 2, 0., 360. * deg);
    auto* solenoidLogical = new G4LogicalVolume(solenoidSolid, material, "SolenoidLogical");
    solenoidLogical->SetVisAttributes(white);
    new G4PVPlacement(G4TranslateZ3D(0.), solenoidLogical, "Solenoid", mother, false, 0,
                      checkOverlaps);
}


void LAMPSTOF::ConstructSD() const
{
    if (!fBTOFLogical || !fFTOFLogical || !fFTOFCutLogical) return;
    auto* manager = G4SDManager::GetSDMpointer();
    auto* detector = manager->FindSensitiveDetector("/LAMPSTOF", false);
    if (!detector) {
        detector = new LAMPSTOFSD("/LAMPSTOF");
        manager->AddNewDetector(detector);
    }
    fBTOFLogical->SetSensitiveDetector(detector);
    fFTOFLogical->SetSensitiveDetector(detector);
    fFTOFCutLogical->SetSensitiveDetector(detector);
}
