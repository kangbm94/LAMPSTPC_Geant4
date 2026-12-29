#ifndef StackingAction_H
#define StackingAction_H

#include "G4UserStackingAction.hh"

class AnalysisManager;

class StackingAction final : public G4UserStackingAction
{
public:
    explicit StackingAction(AnalysisManager& analysis) : analysis_(analysis) {}
    G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* track) override;

private:
    AnalysisManager& analysis_;
};

#endif
