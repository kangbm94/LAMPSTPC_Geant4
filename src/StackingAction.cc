#include "StackingAction.hh"
#include "AnalysisManager.hh"
#include "G4Track.hh"

G4ClassificationOfNewTrack StackingAction::ClassifyNewTrack(const G4Track* track)
{
    // Geant4 assigns the track ID before stacking, ahead of the first transport step.
    analysis_.RecordTrack(*track);
    return fUrgent;
}
