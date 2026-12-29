#pragma once
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <string>
#include <vector>

namespace tpc_view {
/// A ROOT entry and the indices of its tracks that pass the display filter.
struct EventMatch {
    Long64_t entry;
    std::vector<int> tracks;
    int FirstTrack() const { return tracks.empty()?0:tracks.front(); }
};

/// Scans a tracked tree and navigates the events and tracks that satisfy a cut.
struct Selection {
    std::string condition;
    std::vector<EventMatch> events;
    size_t position = 0;

    bool Active() const { return !events.empty(); }
    const EventMatch& Current() const { return events.at(position); }
    std::string Scan(TTree& tree, const std::string& cut, Long64_t start);
    const EventMatch& Step(int direction);
    int NextTrack(int current, int direction) const;
};

/// One simulated particle contributing clusters or electrons to the displayed track.
struct Contributor {
    int id, pdg=0, parent=-1, primary=-1, clusters=0;
    long long electrons=0;
    std::string process;
};

/// Summarizes the two ownership votes and locates changes of contributor along the helix.
struct TrackVotes {
    int clusterID=-1, electronID=-1;
    std::vector<int> owner, layer; // In the stored helix order.
    std::vector<Contributor> contributors;
    int Group(int id) const;
    size_t Focus() const;
};

/// Reads stored truth links and assembles a vote breakdown for each reconstructed track.
struct VoteReader {
    using IDs=TTreeReaderValue<std::vector<int>>;
    TTreeReader& r;
    IDs cluster{r,"clusterOwnerID"}, layer{r,"clusterLayer"}, byCluster{r,"trackClusterOwnerID"},
        byElectron{r,"trackElectronOwnerID"}, offset{r,"SmearedTPCownerOffset"},
        id{r,"SmearedTPCownerTrackID"}, electrons{r,"SmearedTPCownerNElectrons"},
        truth{r,"G4TrackID"}, pdg{r,"G4TrackPDG"}, parent{r,"G4TrackParentID"},
        primary{r,"G4TrackPrimaryID"};
    TTreeReaderValue<std::vector<std::string>> process{r,"G4TrackCreatorProcess"};

    static bool Available(TTree& tree);
    std::vector<TrackVotes> Read(const std::vector<int>& hitCluster,const std::vector<int>& clusterTrack,
                                 const std::vector<int>& indices,const std::vector<int>& counts);
};
}
