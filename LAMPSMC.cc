#include "LAMPSParameterManager.hh"
#include "LAMPSGeometryExport.hh"
#include "LAMPSPhysicsManager.hh"
#include "G4RunManager.hh"
#include "G4UImanager.hh"
#include "PhysicsList.hh"
#include "DetectorConstruction.hh"
#include "ActionInitialization.hh"
#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"

#include <filesystem>
#include <optional>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
namespace {
	void PrintUsage() {
		G4cerr << " Usage: " << G4endl;
		G4cerr << "  LAMPSMC [-c param/config.conf] --export-geometry geometry.root" << G4endl;
		G4cerr << "  LAMPSMC [-c param/config.conf] [--check-config] [-m macro] [-u UIsession] [-r seed] [-f filename] [-b beamProfile]"
			<< G4endl;
		G4cerr << "   Default output is ./Out/Out.root. Use -f to change the file name."
			<< G4endl;
	}
}


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

int main(int argc,char** argv)
{
	// Evaluate arguments
	//

	G4int beamflg=0;
	G4String macro;
	//="optPhoton.mac";
	G4String session;
	G4String filename="Out.root";
	G4String beamname;
	G4double xsh=0;
	G4double ysh=0;

	std::filesystem::path config;
	std::filesystem::path geometry;
	std::optional<G4long> seedOverride;
	bool checkConfig = false;
	for (G4int i = 1; i < argc; ++i) {
		const G4String option = argv[i];
		if (option == "--check-config") {
			checkConfig = true;
			continue;
		}
		if (i + 1 >= argc) {
			PrintUsage();
			return 1;
		}
		const auto* value = argv[++i];
		if      ( option == "-c" ) config  = value;
		else if ( option == "--export-geometry" ) geometry = value;
		else if ( option == "-m" ) macro   = value;
		else if ( option == "-u" ) session = value;
		else if ( option == "-f" ) filename = value;
		else if ( option == "-b" ) {
			beamname = value;
			beamflg++;
		}
		else if ( option == "-r" ) seedOverride = atoi(value);
		else if ( option == "-x" ) xsh  = atof(value);
		else if ( option == "-y" ) ysh  = atof(value);
		else {
			PrintUsage();
			return 1;
		}
	}
	// Validate before creating the output file or initializing Geant4.
	G4long myseed;
	try {
		const auto run = gParamManager.LoadForRun(config);
		myseed = seedOverride.value_or(run.seed);
		G4cout << run.summary << "  Seed=" << myseed << G4endl;
		if (checkConfig) return 0;
		if (!geometry.empty()) {
			ExportLAMPSGeometry(geometry);
			return 0;
		}
	} catch (const std::exception& error) {
		G4cerr << "Configuration error: " << error.what() << G4endl;
		return 1;
	}

	LAMPSPhysicsManager::PrepareData();
	BeamManager beam;
	if (beamflg && !beam.LoadFile(beamname)) return 1;
	AnalysisManager analysis(myseed);
	analysis.CreateQMDFile(filename);

	// Choose the Random engine
	//
	G4Random::setTheEngine(new CLHEP::RanecuEngine);

	// Construct the default run manager
	//
	G4RunManager * runManager = new G4RunManager;


	// Seed the random number generator manually
	G4Random::setTheSeed(myseed);

	// Set mandatory initialization classes
	//
	// Detector construction
	runManager-> SetUserInitialization(new DetectorConstruction());
	G4cout<<"Detector Construction Initialized"<<G4endl;
	// Physics list
	runManager-> SetUserInitialization(new PhysicsList());
	G4cout<<"PhysicsList Initialized"<<G4endl;
	// User action initialization
	runManager-> SetUserInitialization(new ActionInitialization(&analysis, &beam));
	G4cout<<"User Action Initialized"<<G4endl;

	//Generator
	// Initialize G4 kernel
	//
	runManager->Initialize();
	G4cout<<"RunManager Initialized"<<G4endl;

	// Initialize visualization
	//
	G4VisManager* visManager = new G4VisExecutive;
	// G4VisExecutive can take a verbosity argument - see /vis/verbose guidance.
	// G4VisManager* visManager = new G4VisExecutive("Quiet");
	visManager->Initialize();

	// Get the pointer to the User Interface manager
	//
	G4UImanager* UImanager = G4UImanager::GetUIpointer(); 
	UImanager->ApplyCommand("/tracking/verbose 0");
	UImanager->ApplyCommand("/control/verbose 0");
	G4int status = 0;
	if (!macro.empty()) {
		// Batch mode
		G4String command = "/control/execute ";
		status = UImanager->ApplyCommand(command+macro);
	}
	else // Define UI session for interactive mode
	{
		G4UIExecutive * ui = new G4UIExecutive(argc,argv,session);
		UImanager->ApplyCommand("/control/execute vis.mac");
		if (ui->IsGUI())
			UImanager->ApplyCommand("/control/execute gui.mac");
		ui->SessionStart();
		delete ui;
	}

	// Job termination
	// Free the store: user actions, physics_list and detector_description are
	//                 owned and deleted by the run manager, so they should not
	//                 be deleted in the main() program !

	delete visManager;
	delete runManager;
	analysis.CloseFile();

	return status == 0 ? 0 : 1;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
