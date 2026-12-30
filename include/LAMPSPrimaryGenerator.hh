#ifndef LAMPS_PRIMARY_GENERATOR_HH
#define LAMPS_PRIMARY_GENERATOR_HH

#include "G4VUserPrimaryGeneratorAction.hh"
#include <memory>
#include <string>

class BeamManager;
class G4Event;
class G4ParticleGun;

class LAMPSPrimaryGenerator final : public G4VUserPrimaryGeneratorAction
{
public:
    explicit LAMPSPrimaryGenerator(BeamManager* beam);
    ~LAMPSPrimaryGenerator() override;
    void GeneratePrimaries(G4Event* event) override;
    const std::string& Mode() const { return mode_; }

private:
    static void GeneratePions(G4Event* event);
    static void GenerateProtons(G4Event* event);
    static void GenerateMixed(G4Event* event);
    static void GenerateMixedIons(G4Event* event);
    static void GenerateXiPair(G4Event* event);
    void GenerateSinglePion(G4Event* event);
    void GenerateQMD(G4Event* event);

    struct QMDInput;
    const std::string mode_;
    std::unique_ptr<G4ParticleGun> gun_;
    std::unique_ptr<QMDInput> qmd_;
};

#endif
