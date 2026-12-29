#ifndef LAMPS_TPC_OWNERSHIP_CC
#define LAMPS_TPC_OWNERSHIP_CC
#include "../include/TPCOwnership.hh"
#include "TTree.h"
#include <cmath>
#include <stdexcept>

namespace tpc_performance {
void Winners::Bind(TTree& tree, const std::string& prefix)
{
    tree.Branch((prefix+"ID").c_str(),&id);
    tree.Branch((prefix+"Votes").c_str(),&votes);
    tree.Branch((prefix+"Total").c_str(),&total);
}

void Ownership::Bind(TTree& tree)
{
    cluster.Bind(tree,"clusterOwner");
    byCluster.Bind(tree,"trackClusterOwner");
    byElectron.Bind(tree,"trackElectronOwner");
}

void Winners::Add(const Votes& ballot)
{
    int best = -1;
    long long peak = 0, sum = 0;
    for (auto [id,count] : ballot) {
        sum += count;
        if (count > peak) {
            peak = count;
            best = id;
        } else if (count == peak) best = -1; // No unique plurality.
    }
    id.push_back(best);
    votes.push_back(peak);
    total.push_back(sum);
}

Ownership Vote(const Ints& offset, const Ints& owner, const Ints& electrons,
               const Ints& padTotal, const Ints& hitCluster, const Ints& clusterTrack,
               const Ints& trackNClusters)
{
    if (offset.size()!=hitCluster.size()+1 || offset.front()!=0 ||
        owner.size()!=electrons.size() || offset.back()!=int(owner.size()) ||
        padTotal.size()!=hitCluster.size())
        throw std::runtime_error("Invalid pad ownership vectors");

    std::vector<Votes> clusters(clusterTrack.size());
    for (size_t h=0; h<hitCluster.size(); ++h) {
        auto& ballot = clusters.at(hitCluster[h]);
        if (offset[h+1]<=offset[h] || offset[h+1]>int(owner.size()))
            throw std::runtime_error("Invalid pad contributor range");
        long long sum = 0;
        for (int i=offset[h]; i<offset[h+1]; ++i) {
            if (owner[i]<=0 || electrons[i]<=0) throw std::runtime_error("Invalid pad contributor");
            ballot[owner[i]] += electrons[i];
            sum += electrons[i];
        }
        if (sum!=padTotal[h]) throw std::runtime_error("Pad electron count mismatch");
    }

    Ownership result;
    std::vector<Votes> byCluster(trackNClusters.size()), byElectron(trackNClusters.size());
    Ints sizes(trackNClusters.size(),0);
    for (size_t c=0; c<clusters.size(); ++c) {
        if (clusters[c].empty()) throw std::runtime_error("Cluster has no pad hits");
        result.cluster.Add(clusters[c]);
        const int track = clusterTrack[c];
        if (track==-1) continue;
        ++sizes.at(track);
        const int winner = result.cluster.id.back();
        if (winner>0) ++byCluster[track][winner];
        // Keep all electrons, including those from tied and minority contributions.
        for (auto [id,count] : clusters[c]) byElectron[track][id] += count;
    }
    if (sizes!=trackNClusters) throw std::runtime_error("Inconsistent cluster membership");
    for (size_t t=0; t<sizes.size(); ++t) {
        result.byCluster.Add(byCluster[t]);
        result.byElectron.Add(byElectron[t]);
    }
    return result;
}

std::vector<ClusterQuality> Quality(const Ints& clusterOwner, const Ints& clusterTrack,
                                    const Ints& trackNClusters, const Ints& trackOwner)
{
    if (clusterOwner.size()!=clusterTrack.size() || trackNClusters.size()!=trackOwner.size())
        throw std::runtime_error("Inconsistent cluster quality inputs");
    std::vector<ClusterQuality> result(trackOwner.size());
    std::map<int,int> available;
    for (size_t c=0; c<clusterOwner.size(); ++c) {
        const int id = clusterOwner[c], t = clusterTrack[c];
        if (id<0) continue;
        ++available[id]; // Include unassigned clusters and those claimed by another track.
        if (t>=0 && trackOwner.at(t)==id) ++result[t].matched;
    }
    for (size_t t=0; t<result.size(); ++t) {
        auto& q = result[t];
        q.ownerID = trackOwner[t];
        if (q.ownerID<0) continue;
        q.available = available[q.ownerID];
        if (trackNClusters[t]) q.purity = double(q.matched)/trackNClusters[t];
        if (q.available) q.efficiency = double(q.matched)/q.available;
    }
    return result;
}
}
#endif
