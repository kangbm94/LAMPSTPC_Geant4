#pragma once
#include <limits>
#include <map>
#include <string>
#include <vector>

class TTree;

namespace tpc_performance {
using Ints = std::vector<int>;
using Reals = std::vector<double>;
using Counts = std::vector<long long>;
using Votes = std::map<int,long long>;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

/// Records the winning Geant4 track ID, its votes and the total. A tie or empty ballot yields ID -1.
struct Winners {
    Ints id;
    Counts votes, total;
    void Add(const Votes& ballot);
    void Bind(TTree& tree, const std::string& prefix);
};

// For split tracks prefer more winning votes, then a larger winning fraction.
// Iteration in track order keeps the first index on an exact tie.
inline bool PreferTrack(int i, int old, const Counts& votes, const Counts& total)
{
    return old<0 || votes.at(i)>votes.at(old) ||
           (votes.at(i)==votes.at(old) && total.at(i)<total.at(old));
}

/// Stores each cluster's owner by electron count. For each reconstructed track,
/// records the winners of the cluster vote and the combined electron vote.
struct Ownership {
    Winners cluster, byCluster, byElectron;
    void Bind(TTree& tree);
};

Ownership Vote(const Ints& offset, const Ints& owner, const Ints& electrons,
               const Ints& padTotal, const Ints& hitCluster, const Ints& clusterTrack,
               const Ints& trackNClusters);

/// Measures how many clusters of the selected truth particle were recovered
/// and what fraction of the reconstructed track they occupy.
struct ClusterQuality {
    int ownerID = -1, matched = 0, available = 0;
    double purity = missing, efficiency = missing;
};

std::vector<ClusterQuality> Quality(const Ints& clusterOwner, const Ints& clusterTrack,
                                    const Ints& trackNClusters, const Ints& trackOwner);
}
