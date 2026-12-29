#include "DetectorConstruction.hh"
#include "MagneticField.hh"
#include "Target.hh"
#include "TargetSD.hh"

#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4FieldManager.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SDManager.hh"
#include "G4Sphere.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Tubs.hh"
#include "G4VisAttributes.hh"

G4ThreadLocal MagneticField* DetectorConstruction::fMagneticField = 0;
G4ThreadLocal G4FieldManager* DetectorConstruction::fFieldMgr = 0;
	DetectorConstruction::DetectorConstruction()
: G4VUserDetectorConstruction()
{

	//	mppc_z=Scintz;
	//Detector Position

}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

DetectorConstruction::~DetectorConstruction(){}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* DetectorConstruction::Construct()
{
	bool checkOverlaps = false;
	// ------------- Materials -------------

	ConstructMaterials();
	auto air = G4Material::GetMaterial("G4_AIR");
	auto iron = G4Material::GetMaterial("G4_Fe");	 

	double Solenoid_r1 = 800*mm,Solenoid_r2 = 900*mm,Solenoid_l = 3000*mm;	

	//geometries---
	auto worldSolid 
	= new G4Box("worldBox",3.*m,3.*m,3.*m);
	auto worldLogical
	= new G4LogicalVolume(worldSolid,air,"worldLogical");
	auto worldPhysical
	= new G4PVPlacement(0,G4ThreeVector(),worldLogical,"worldPhysical",0,
						false,0,checkOverlaps);



	//
	// ------------- Volumes --------------
	//
	auto TargetSolid
		= new G4Sphere("targetSolid",fTargetR/2*mm,fTargetR*mm,0,360*deg,0,180*deg);
	TargetLogical
		= new G4LogicalVolume(TargetSolid,air,"TargetLogical");

	auto LAMPSSolenoid
		= new G4Tubs("LAMPSSolenoid",Solenoid_r1, Solenoid_r2,Solenoid_l, 0,360*deg);
	auto LAMPSSolenoidLogical
		= new G4LogicalVolume(LAMPSSolenoid,iron, "LAMPSSolenoidLogical");
	auto LAMPSBFieldSolid
		= new G4Tubs("LAMPSBFieldSolid",0, Solenoid_r2+100*mm,Solenoid_l+200*mm, 0,360*deg);
	LAMPSBFieldLogical
		= new G4LogicalVolume(LAMPSBFieldSolid,air,"LAMPSBFieldLogical");
	auto TargetPhysical
		= new G4PVPlacement(0,G4ThreeVector(fTargetX*mm,fTargetY*mm,fTargetZ*mm),TargetLogical,"TargetLogical",LAMPSBFieldLogical,false,0,checkOverlaps);

	auto visAttributes = new G4VisAttributes(G4Colour(1.0,1.0,1.0));
	new G4PVPlacement(0,G4ThreeVector(),LAMPSBFieldLogical,"LAMPSBFieldLogical",
	worldLogical,false,0,checkOverlaps);
	visAttributes->SetVisibility(false);
	LAMPSBFieldLogical->SetVisAttributes(visAttributes);
	worldLogical->SetVisAttributes(visAttributes);

	fTPC.Construct(LAMPSBFieldLogical, checkOverlaps);
	fTOF.Construct(LAMPSBFieldLogical, checkOverlaps);

	return worldPhysical;
}

void DetectorConstruction::ConstructMaterials()
{
	auto nistManager = G4NistManager::Instance();

	// Air 
	nistManager->FindOrBuildMaterial("G4_AIR");

	// With a density different from the one defined in NIST
	nistManager->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");


	//Iron
	nistManager->FindOrBuildMaterial("G4_Fe");
	// Vacuum "Galactic"
	// nistManager->FindOrBuildMaterial("G4_Galactic");

	G4cout << G4endl << "The materials defined are : " << G4endl << G4endl;
	G4cout << *(G4Material::GetMaterialTable()) << G4endl;
}

void DetectorConstruction::ConstructSDandField()
{
  // sensitive detectors -----------------------------------------------------
	auto sdManager = G4SDManager::GetSDMpointer();
	G4String SDname;
		
	TargetSD* TargetDet = new TargetSD(SDname = "/Target");
	sdManager->AddNewDetector(TargetDet);
	TargetLogical->SetSensitiveDetector(TargetDet);	

	fTOF.ConstructSD();
	fTPC.ConstructSD();

  // magnetic field ----------------------------------------------------------
	fMagneticField = new MagneticField();
	fFieldMgr = new G4FieldManager();
	fFieldMgr->SetDetectorField(fMagneticField);
	fFieldMgr->CreateChordFinder(fMagneticField);
	G4bool forceToAllDaughters = true;
	LAMPSBFieldLogical->SetFieldManager(fFieldMgr, forceToAllDaughters);
}    
