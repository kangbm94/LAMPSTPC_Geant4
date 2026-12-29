#pragma once
#include "TPCEventIO.hh"
#include <functional>
#include <unordered_set>

namespace tpc_io {
/// Copies generator records into the tracked file independently of the selected pad source.
/// In electron mode it also preserves Geant4 production records for truth matching.
class TruthWriter {
    TTree& input;
    TTreeReader& reader;
    TTree& output;
    std::vector<std::function<void()>> copy;
    std::vector<size_t> selected;
    std::unique_ptr<TTreeReaderValue<Ints>> ids, parents;
    std::shared_ptr<TTreeReaderValue<std::vector<std::string>>> processes;
    bool voting;
    Ints offset, ownerID, ownerCount, matched, available;
    Reals purity, efficiency;
    tpc_performance::Ownership votes;

    template<class T>
    void CopyBranch(const char* name)
    {
        if (!input.GetBranch(name)) return;
        auto source = std::make_shared<TTreeReaderValue<T>>(reader,name);
        auto value = std::make_shared<T>();
        output.Branch(name,value.get());
        copy.emplace_back([source,value] { *value = **source; });
    }

    template<class T>
    std::shared_ptr<TTreeReaderValue<T>> Production(const char* name)
    {
        if (!input.GetBranch(name)) return {};
        auto source = std::make_shared<TTreeReaderValue<T>>(reader,name);
        auto values = std::make_shared<T>();
        output.Branch(name,values.get());
        copy.emplace_back([this,source,values] {
            values->clear();
            for (auto i : selected) values->push_back((**source).at(i));
        });
        return source;
    }

public:
    TruthWriter(TTree& data, PadReader& pads, TTree& tree)
        : input(data), reader(pads.reader), output(tree), voting(bool(pads.ownerOffset))
    {
        CopyBranch<std::string>("genMode");
        CopyBranch<Long64_t>("genSeed");
        CopyBranch<int>("genN");
        for (auto key : {"genPDG","genTrackID"}) CopyBranch<Ints>(key);
        for (auto key : {"genPx","genPy","genPz","genX","genY","genZ"}) CopyBranch<Reals>(key);
        // DisplayTPC uses the original step coordinates even for smeared pad fits.
        for (auto key : {"TPCrawX","TPCrawY","TPCrawZ","TOFX","TOFY","TOFZ","TOFTime","TOFEdep"})
            CopyBranch<Reals>(key);
        for (auto key : {"TOFDetector","TOFSegment","TOFTrackID"}) CopyBranch<Ints>(key);
        if (!voting) return;
        tree.Branch("SmearedTPCownerOffset",&offset);
        tree.Branch("SmearedTPCownerTrackID",&ownerID);
        tree.Branch("SmearedTPCownerNElectrons",&ownerCount);
        votes.Bind(tree);
        tree.Branch("trackNMatchedClusters",&matched);
        tree.Branch("trackNTruthClusters",&available);
        tree.Branch("trackClusterPurity",&purity);
        tree.Branch("trackClusterEfficiency",&efficiency);
        if (!input.GetBranch("G4TrackID") || !input.GetBranch("G4TrackParentID")) return;
        ids = std::make_unique<TTreeReaderValue<Ints>>(reader,"G4TrackID");
        parents = std::make_unique<TTreeReaderValue<Ints>>(reader,"G4TrackParentID");
        for (auto key : {"G4TrackID","G4TrackParentID","G4TrackPrimaryID","G4TrackPDG"})
            Production<Ints>(key);
        for (auto key : {"G4TrackCharge","G4TrackPx","G4TrackPy","G4TrackPz","G4TrackKineticEnergy",
                         "G4TrackX","G4TrackY","G4TrackZ","G4TrackTime"}) Production<Reals>(key);
        processes = Production<std::vector<std::string>>("G4TrackCreatorProcess");
    }

    void Set(const TPCEvent& event)
    {
        if (ids) {
            std::unordered_set<int> contributors(event.ownerTrackID.begin(),event.ownerTrackID.end());
            selected.clear();
            for (size_t i=0; i<(**ids).size(); ++i) {
                const bool deposited = contributors.erase((**ids)[i]);
                // Include neutral intermediate particles and daughters with no hits
                // so offline decay studies can measure tracking losses.
                if (deposited || (**parents).at(i)==0 || (processes && (**processes).at(i)=="Decay"))
                    selected.push_back(i);
            }
            if (!contributors.empty()) throw std::runtime_error("Unknown Geant4 pad contributor");
        }
        for (const auto& fill : copy) fill();
        if (!voting) return;
        offset = event.ownerOffset;
        ownerID = event.ownerTrackID;
        ownerCount = event.ownerNElectrons;
        votes = event.ownership;
        matched.clear();
        available.clear();
        purity.clear();
        efficiency.clear();
        for (const auto& t : event.tracks) {
            matched.push_back(t.truth.matched);
            available.push_back(t.truth.available);
            purity.push_back(t.truth.purity);
            efficiency.push_back(t.truth.efficiency);
        }
    }
};
}
