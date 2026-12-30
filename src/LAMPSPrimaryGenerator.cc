#include "LAMPSPrimaryGenerator.hh"
#include "LAMPSParameterManager.hh"
#include "BeamManager.hh"
#include "Target.hh"

#include "G4AntiXiMinus.hh"
#include "G4Event.hh"
#include "G4IonTable.hh"
#include "G4ParticleGun.hh"
#include "G4PionMinus.hh"
#include "G4PionPlus.hh"
#include "G4Proton.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4RandomDirection.hh"
#include "G4SystemOfUnits.hh"
#include "G4XiMinus.hh"
#include "Randomize.hh"
#include "TBranch.h"
#include "TTree.h"
#include <array>
#include <cmath>
#include <vector>

struct LAMPSPrimaryGenerator::QMDInput {
    static constexpr int capacity = 300;
    TTree& tree; // Owned by the input file in BeamManager.
    Long64_t entry = 0;
    int count = 0;
    int a[capacity], z[capacity];
    double px[capacity], py[capacity], pz[capacity];

    explicit QMDInput(TTree& input) : tree(input)
    {
        tree.SetBranchAddress("np", &count);
        tree.SetBranchAddress("A", a);
        tree.SetBranchAddress("Z", z);
        tree.SetBranchAddress("px", px);
        tree.SetBranchAddress("py", py);
        tree.SetBranchAddress("pz", pz);
    }

    ~QMDInput() { tree.ResetBranchAddresses(); }

    bool ReadNext()
    {
        // Check the multiplicity before ROOT fills the variable-length arrays.
        if (tree.GetBranch("np")->GetEntry(entry) <= 0 || count < 0 || count > capacity)
            return false;
        return tree.GetEntry(entry++) > 0;
    }
};

LAMPSPrimaryGenerator::LAMPSPrimaryGenerator(BeamManager* beam)
    : mode_(beam->ProfileMode() ? "qmd" : gParamManager.GENERATOR.Mode())
{
    if (mode_ == "single" || mode_ == "qmd") {
        gun_ = std::make_unique<G4ParticleGun>();
        gun_->SetParticlePosition(G4ThreeVector(fTargetX*mm, fTargetY*mm, fTargetZ*mm));
    }
    if (mode_ == "qmd")
        qmd_ = std::make_unique<QMDInput>(*beam->GetBeam()->Get<TTree>("tree"));
    G4cout << "Primary generator: " << mode_ << G4endl;
}

LAMPSPrimaryGenerator::~LAMPSPrimaryGenerator() = default;

void LAMPSPrimaryGenerator::GeneratePrimaries(G4Event* event)
{
    if (mode_ == "pion") GeneratePions(event);
    else if (mode_ == "proton") GenerateProtons(event);
    else if (mode_ == "mixed") GenerateMixed(event);
    else if (mode_ == "mixed_ions") GenerateMixedIons(event);
    else if (mode_ == "xi") GenerateXiPair(event);
    else if (mode_ == "single") GenerateSinglePion(event);
    else if (mode_ == "qmd") GenerateQMD(event);
}

namespace {
int RandomMultiplicity()
{
    return 10 + static_cast<int>(10 * G4UniformRand());
}

G4ParticleDefinition* RandomPion()
{
    if (G4UniformRand() < 0.5) return G4PionPlus::Definition();
    return G4PionMinus::Definition();
}

struct IsotropicPrimary {
    G4ParticleDefinition* particle;
    double minP = 0.1; // GeV/c
    double maxP = 1.0;
};

template <typename SelectParticle>
void GenerateIsotropic(G4Event* event, int count, SelectParticle selectParticle)
{
    auto* vertex = new G4PrimaryVertex(fTargetX*mm, fTargetY*mm, fTargetZ*mm, 0.);
    for (int i = 0; i < count; ++i) {
        const auto [particle, minP, maxP] = selectParticle(i);
        const double magnitude = (minP + (maxP - minP) * G4UniformRand()) * GeV;
        const auto p = magnitude * G4RandomDirection();
        vertex->SetPrimary(new G4PrimaryParticle(particle, p.x(), p.y(), p.z()));
    }
    event->AddPrimaryVertex(vertex);
}
} // namespace

void LAMPSPrimaryGenerator::GeneratePions(G4Event* event)
{
    GenerateIsotropic(event, RandomMultiplicity(), [](int) { return IsotropicPrimary{RandomPion()}; });
}

void LAMPSPrimaryGenerator::GenerateProtons(G4Event* event)
{
    GenerateIsotropic(event, RandomMultiplicity(), [](int) { return IsotropicPrimary{G4Proton::Definition()}; });
}

void LAMPSPrimaryGenerator::GenerateMixed(G4Event* event)
{
    const int count = RandomMultiplicity();
    std::vector<G4ParticleDefinition*> particles(count);
    // Redraw only the species if the event is pure, preserving the multiplicity.
    int protons;
    do {
        protons = 0;
        for (auto& particle : particles) {
            if (G4UniformRand() < 0.5) {
                particle = G4Proton::Definition();
                ++protons;
            } else {
                particle = RandomPion();
            }
        }
    } while (protons == 0 || protons == count);
    GenerateIsotropic(event, count, [&](int i) { return IsotropicPrimary{particles[i]}; });
}

void LAMPSPrimaryGenerator::GenerateMixedIons(G4Event* event)
{
    auto* ions = G4IonTable::GetIonTable();
    const auto ion = [ions](int z, int a) {
        // Geant4 takes the total momentum, while the ion range is per nucleon.
        return IsotropicPrimary{ions->GetIon(z, a, 0.), a * 0.05, a * 0.5};
    };
    const std::array<IsotropicPrimary, 9> species{{
        {G4PionPlus::Definition(), 0.05, 0.5},
        {G4PionMinus::Definition(), 0.05, 0.5},
        {G4Proton::Definition()},
        ion(1, 2), ion(1, 3), ion(2, 3), ion(2, 4), ion(3, 6), ion(3, 7)
    }};
    const int count = 10 + static_cast<int>(21 * G4UniformRand());
    GenerateIsotropic(event, count, [&](int) {
        return species[static_cast<std::size_t>(species.size() * G4UniformRand())];
    });
}

void LAMPSPrimaryGenerator::GenerateXiPair(G4Event* event)
{
    auto* vertex = new G4PrimaryVertex(fTargetX*mm, fTargetY*mm, fTargetZ*mm, 0.);
    // The lab is the pair rest frame. Geant4 transports and decays both hyperons.
    const auto p = (1.*GeV)*G4RandomDirection();
    auto* xi = new G4PrimaryParticle(G4XiMinus::Definition(), p.x(), p.y(), p.z());
    auto* antiXi = new G4PrimaryParticle(G4AntiXiMinus::Definition(), -p.x(), -p.y(), -p.z());
    xi->SetPolarization(0.,0.,0.);
    antiXi->SetPolarization(0.,0.,0.);
    vertex->SetPrimary(xi);
    vertex->SetPrimary(antiXi);
    event->AddPrimaryVertex(vertex);
}

void LAMPSPrimaryGenerator::GenerateSinglePion(G4Event* event)
{
    auto* pion = G4PionPlus::Definition();
    gun_->SetParticleDefinition(pion);
    const double mass = pion->GetPDGMass();
    const double p = G4UniformRand()*GeV;
    const double phi = G4UniformRand()*360*deg;
    const double theta = std::acos(2*(G4UniformRand()-0.5));
    gun_->SetParticleEnergy(std::sqrt(p*p + mass*mass) - mass);
    gun_->SetParticleMomentumDirection(G4ThreeVector(std::cos(phi)*std::sin(theta),
                                                     std::sin(phi)*std::sin(theta),
                                                     std::cos(theta)));
    gun_->GeneratePrimaryVertex(event);
}

void LAMPSPrimaryGenerator::GenerateQMD(G4Event* event)
{
    auto& input = *qmd_;
    if (!input.ReadNext()) {
        G4Exception("LAMPSPrimaryGenerator::GenerateQMD", "LAMPSMC002", FatalException,
                    "Missing QMD event or particle count outside the input buffer.");
        return;
    }

    auto* ions = G4IonTable::GetIonTable();
    for (int i = 0; i < input.count; ++i) {
        if (input.z[i] == 0) continue;
        gun_->SetParticleDefinition(ions->GetIon(input.z[i], input.a[i], 0.));
        gun_->SetParticleCharge(input.z[i]*eplus);
        gun_->SetParticleMomentum(G4ThreeVector(input.px[i], input.py[i], input.pz[i]));
        gun_->GeneratePrimaryVertex(event);
    }

    // Preserve the additional random positive pions in the QMD event model.
    const int nPions = static_cast<int>(G4UniformRand()*input.count);
    for (int i = 0; i < nPions; ++i) GenerateSinglePion(event);
}
