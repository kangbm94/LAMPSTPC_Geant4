#include "LAMPSTPC.hh"
#include "LAMPSPadGeometry.hh"
#include "LAMPSTPCSD.hh"
#include "LAMPSParameterManager.hh"

#include "G4ThreeVector.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4Colour.hh"
#include "G4VisAttributes.hh"

#include "G4LogicalVolume.hh"
#include "G4UserLimits.hh"
#include "G4PVPlacement.hh"
#include "G4SDManager.hh"

#include "G4Polyhedra.hh"
#include "G4Tubs.hh"
#include "G4Transform3D.hh"
#include "G4SubtractionSolid.hh"
#include "G4UnionSolid.hh"

namespace {
    const G4double TPCDriftLength = 1200.0 * mm;
    const G4double TPCInnerRadius = lamps_pad::innerRadius * mm;
    const G4double TPCOuterRadius =  535.0 * mm;
    const G4double sectorAngle = 360. * deg / lamps_pad::nSectors;
    const G4double TPCPhi0 = -0.5 * sectorAngle;
    const G4double padLayerThickness = 1.e-6 * mm;

    const G4double FieldcageLength = 1213.0 * mm;
    const G4double FieldcageOuterApothem_in = 535.0 * mm;
    const G4double FieldcageOuterThickness = 10.6 * mm; // Rohacell
    const G4double FieldcageOuterApothem_out = FieldcageOuterApothem_in + FieldcageOuterThickness;

    const G4double FieldcageInnerRadius_in = 104.7 * mm;
    const G4double FieldcageInnerThickness = 0.3 * mm; // G10


    G4Material* GetG10(){
        if (auto* g10 = G4Material::GetMaterial("NemaG10", false)) return g10;

        // Same G10 recipe as MaterialList.cc, which is not initialized by this detector.
        auto* nist = G4NistManager::Instance();
        auto* g10 = new G4Material("NemaG10", 1.700 * g/cm3, 4);
        g10->AddElement(nist->FindOrBuildElement("Si"), 1);
        g10->AddElement(nist->FindOrBuildElement("O"), 2);
        g10->AddElement(nist->FindOrBuildElement("C"), 3);
        g10->AddElement(nist->FindOrBuildElement("H"), 3);
        return g10;
    }

    G4Material* GetRohacell(){
        if (auto* foam = G4Material::GetMaterial("Rohacell71IGF", false)) return foam;

        // Single-material outer wall. Approximate PMI repeat unit and nominal 71 IG-F density.
        auto* nist = G4NistManager::Instance();
        auto* foam = new G4Material("Rohacell71IGF", 75 * mg/cm3, 4);
        foam->AddElement(nist->FindOrBuildElement("C"), 8);
        foam->AddElement(nist->FindOrBuildElement("H"), 11);
        foam->AddElement(nist->FindOrBuildElement("N"), 1);
        foam->AddElement(nist->FindOrBuildElement("O"), 2);
        return foam;
    }

    G4Material* GetP20(){
        if (auto* gas = G4Material::GetMaterial("P20", false)) return gas;

        auto* nist = G4NistManager::Instance();
        auto* argon = nist->FindOrBuildMaterial("G4_Ar");
        auto* methane = nist->FindOrBuildMaterial("G4_METHANE");

        // P20 is 80% Ar and 20% CH4 by volume. AddMaterial takes mass fractions.
        const auto arDensity = 0.80 * argon->GetDensity();
        const auto ch4Density = 0.20 * methane->GetDensity();
        const auto density = arDensity + ch4Density;
        auto* gas = new G4Material("P20", density, 2, kStateGas,
                                argon->GetTemperature(), argon->GetPressure());
        gas->AddMaterial(argon, arDensity / density);
        gas->AddMaterial(methane, ch4Density / density);
        return gas;
    }
}

G4LogicalVolume* LAMPSTPC::BuildActiveVolume(){
    const G4double TPCZPlane[2] = {
        -0.5 * TPCDriftLength,
        0.5 * TPCDriftLength
    };
    const G4double TPCRInner[2] = {
        0.0 * mm,
        0.0 * mm
    };
    const G4double TPCROuter[2] = {
        TPCOuterRadius,
        TPCOuterRadius
    };
    auto solidTPCOuter = new G4Polyhedra(
        "TPCOuter",TPCPhi0,360.0 * deg,lamps_pad::nSectors,2,
        TPCZPlane,TPCRInner,TPCROuter);
    auto solidTPCInner = new G4Tubs(
        "TPCInner",
        0.0 * mm,TPCInnerRadius,
        0.5 * TPCDriftLength + 1.0 * mm,
        0.0 * deg,360.0 * deg);
    auto solidTPCDrift = new G4SubtractionSolid(
        "TPCDrift", solidTPCOuter, solidTPCInner);

    return new G4LogicalVolume(solidTPCDrift, GetP20(), "TPCDrift");
}
G4LogicalVolume* LAMPSTPC::BuildFieldCageOuter(){
    const G4double FieldcageZPlane[2] = {
        -0.5 * FieldcageLength,
        0.5 * FieldcageLength
    };
    const G4double FieldcageInner[2] = {
        FieldcageOuterApothem_in,
        FieldcageOuterApothem_in
    };
    const G4double FieldcageOuter[2] = {
        FieldcageOuterApothem_out,
        FieldcageOuterApothem_out
    };
    auto* outerSolid = new G4Polyhedra(
        "FieldCageOuter",TPCPhi0,360.0 * deg,lamps_pad::nSectors,2,
        FieldcageZPlane,FieldcageInner,FieldcageOuter);

    return new G4LogicalVolume(outerSolid, GetRohacell(), "FieldCageOuter");
}
G4LogicalVolume* LAMPSTPC::BuildFieldCageInner(){
    auto* innerSolid = new G4Tubs(
        "FieldCageInner",
        FieldcageInnerRadius_in,FieldcageInnerRadius_in + FieldcageInnerThickness,
        0.5 * FieldcageLength + 1.0 * mm,
        0.0 * deg,360.0 * deg);
    return new G4LogicalVolume(innerSolid, GetG10(), "FieldCageInner");
}



G4LogicalVolume* LAMPSTPC::BuildPadLayers(int layer){
    const auto radius = lamps_pad::layerRadius(layer) * mm;
    const int padConfig = gParamManager.GEOM.Get("PadConfig");
    const auto thickness = padConfig == 1 ? lamps_pad::padLength * mm : padLayerThickness;
    const auto rMin = radius - 0.5 * thickness;
    const auto rMax = radius + 0.5 * thickness;
    const auto halfLength = 0.5 * TPCDriftLength;
    // Model partial rings as one active arc per sector.
    const bool full = lamps_pad::isFullLayer(layer);
    const auto span = full ? 360. * deg
        : sectorAngle * lamps_pad::padsInSectorLayer(layer) / lamps_pad::columnsPerSector(layer);
    const auto start = full ? TPCPhi0 : TPCPhi0 - 0.5 * span;
    auto* solid = new G4Tubs("PadLayer", rMin, rMax, halfLength, start, span);

    // All layers and their sector copies share this limit for the lifetime of the geometry.
    static G4UserLimits padLimits(3.0 * mm);
    auto* logical = new G4LogicalVolume(solid, GetP20(), "PadLayer");
    logical->SetUserLimits(&padLimits);
    logical->SetVisAttributes(G4VisAttributes(G4Colour(1., 165. / 255., 0.)));
    return logical;
}

void LAMPSTPC::Construct(G4LogicalVolume* mother, G4bool checkOverlaps)
{
    int PadConfig = gParamManager.GEOM.Get("PadConfig");
    G4cout << "Constructing LAMPSTPC with PadConfig = " << PadConfig << G4endl;
    fPadLayers.clear();
    fActiveVolume = BuildActiveVolume();
    fActiveVolume->SetVisAttributes(G4VisAttributes(G4Colour(1., 165. / 255., 0.)));
    new G4PVPlacement(nullptr, G4ThreeVector(), fActiveVolume, "LAMPSTPC",
                      mother, false, 0, checkOverlaps);
    for (int layer = 0; layer < lamps_pad::nLayers; ++layer) {
        auto* padLayer = BuildPadLayers(layer);
        fPadLayers.push_back(padLayer);
        // Keep the layer number as the hit ID for every arc of this ring.
        const int copies = lamps_pad::isFullLayer(layer) ? 1 : lamps_pad::nSectors;
        for (int sector = 0; sector < copies; ++sector) {
            new G4PVPlacement(G4RotateZ3D(sector * sectorAngle), padLayer, "PadLayer",
                            fActiveVolume, false, layer, checkOverlaps);
        }
    }
    ConstructFieldCage(mother, checkOverlaps);
}

void LAMPSTPC::ConstructFieldCage(G4LogicalVolume* mother, G4bool checkOverlaps)
{
    fFieldCageOuter = BuildFieldCageOuter();
    new G4PVPlacement(nullptr, G4ThreeVector(), fFieldCageOuter, "FieldCageOuter",
                      mother, false, 0, checkOverlaps);
    fFieldCageInner = BuildFieldCageInner();
    new G4PVPlacement(nullptr, G4ThreeVector(), fFieldCageInner, "FieldCageInner",
                      mother, false, 0, checkOverlaps);
}

void LAMPSTPC::ConstructSD() const
{
    if (fPadLayers.empty()) return;
    auto* manager = G4SDManager::GetSDMpointer();
    auto* detector = manager->FindSensitiveDetector("/LAMPSTPC", false);
    if (!detector) {
        detector = new LAMPSTPCSD("/LAMPSTPC");
        manager->AddNewDetector(detector);
    }
    for (auto* layer : fPadLayers) {
        layer->SetSensitiveDetector(detector);
    }
}
