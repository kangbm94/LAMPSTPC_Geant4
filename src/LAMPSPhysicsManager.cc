#include "LAMPSPhysicsManager.hh"
#include "LAMPSGeant4Datasets.hh"

#include "G4DecayPhysics.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4HadronElasticPhysics.hh"
#include "G4HadronPhysicsFTFP_BERT.hh"
#include "G4IonPhysics.hh"
#include "G4StoppingPhysics.hh"
#include "G4VModularPhysicsList.hh"

#include <cstdlib>
#include <filesystem>
#include <string>

void LAMPSPhysicsManager::PrepareData()
{
    // Individual dataset variables take precedence over GEANT4_DATA_DIR.
    // Replace only stale versioned names when the selected toolkit has a match.
    const auto* root = std::getenv("GEANT4_DATA_DIR");
    if (!root) return;
    const std::filesystem::path dataDir(root);
    for (const auto& dataset : lampsGeant4Datasets) {
        const auto* value = std::getenv(dataset.variable);
        if (!value) continue;
        const auto folder = std::filesystem::path(value).filename().string();
        const std::string name(dataset.name);
        if (folder == dataset.folder || folder.rfind(name, 0) != 0 ||
            folder.size() == name.size() ||
            folder.find_first_not_of("0123456789.", name.size()) != std::string::npos)
            continue;
        const auto expected = dataDir / dataset.folder;
        if (!std::filesystem::is_directory(expected)) continue;
#ifdef _WIN32
        _putenv_s(dataset.variable, expected.string().c_str());
#else
        setenv(dataset.variable, expected.c_str(), 1);
#endif
        G4cout << "Using " << dataset.folder << " instead of inherited " << folder << G4endl;
    }
}

void LAMPSPhysicsManager::RegisterPhysics(G4VModularPhysicsList& list)
{
    // Geant4 owns each constructor and calls its particle and process hooks.
    list.RegisterPhysics(new G4EmStandardPhysics_option4());
    list.RegisterPhysics(new G4DecayPhysics());
    list.RegisterPhysics(new G4HadronElasticPhysics());
    list.RegisterPhysics(new G4HadronPhysicsFTFP_BERT());
    list.RegisterPhysics(new G4StoppingPhysics());
    list.RegisterPhysics(new G4IonPhysics());
}
