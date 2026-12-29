#include "ActionInitialization.hh"
#include "LAMPSPrimaryGenerator.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"
#include "StackingAction.hh"
#include "EventAction.hh"
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

ActionInitialization::ActionInitialization(AnalysisManager* AnalysisMan,BeamManager* BeamMan)
 : G4VUserActionInitialization()
{
	ana=AnalysisMan;
	beam=BeamMan;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

ActionInitialization::~ActionInitialization()
{}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void ActionInitialization::BuildForMaster() const
{
  SetUserAction(new RunAction(ana));
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void ActionInitialization::Build() const
{
  SetUserAction(new RunAction(ana));
  SetUserAction(new EventAction(ana));
  auto* generator = new LAMPSPrimaryGenerator(beam);
  ana->SetGeneratorMode(generator->Mode());
  SetUserAction(generator);
  SetUserAction(new SteppingAction(ana));
  SetUserAction(new StackingAction(*ana));
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
