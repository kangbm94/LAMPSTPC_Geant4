#include "../include/TPCDisplaySelection.hh"
#include "TTreeFormula.h"
#include "TLeaf.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>

namespace tpc_view {
std::string Selection::Scan(TTree& tree, const std::string& cut, Long64_t start)
{
    *this = {};
    if (cut.empty() || cut=="all") return {};
    if ((cut=="ambiguous" || cut=="disagree") && (!tree.GetBranch("trackClusterOwnerID") ||
        (cut=="disagree" && !tree.GetBranch("trackElectronOwnerID"))))
        return "This condition needs a tracked file with electron-mode ownership votes";
    condition=cut;
    const std::string expression = cut=="ambiguous" ? "trackClusterOwnerID<0" :
        cut=="disagree" ? "trackClusterOwnerID!=trackElectronOwnerID" : cut;
    TTreeFormula test("displaySelection",expression.c_str(),&tree);
    if (test.GetNdim()<=0) return "Invalid condition or missing branch: "+expression;
    auto* count=tree.GetLeaf("nTracks");
    if (!count) return "Missing nTracks";
    const bool scalar=test.GetMultiplicity()==0;
    size_t matches=0;
    for (Long64_t entry=0;entry<tree.GetEntries();++entry) {
        // Load only the count and formula branches. Do not draw or reconstruct skipped events.
        if (tree.LoadTree(entry)<0 || count->GetBranch()->GetEntry(entry)<=0)
            return "Cannot read entry "+std::to_string(entry);
        const int n=int(count->GetValue());
        const int size=test.GetNdata();
        if (!scalar && size!=n)
            return "Use an event scalar or a condition with one value per reconstructed track";
        EventMatch match{entry,{}};
        for (int i=0;i<size;++i) {
            const double pass=test.EvalInstance(i);
            if (std::isfinite(pass) && pass!=0.) match.tracks.push_back(i);
        }
        if (match.tracks.empty()) continue;
        if (scalar) {
            match.tracks.clear();
            for (int i=0;i<n;++i) match.tracks.push_back(i);
        }
        matches+=match.tracks.size();
        events.push_back(std::move(match));
    }
    if (events.empty()) return "No matching events for "+expression;
    auto first=std::lower_bound(events.begin(),events.end(),start,
        [](const EventMatch& event,Long64_t entry){return event.entry<entry;});
    position=first==events.end()?0:first-events.begin();
    std::cout<<expression<<" selects "<<matches<<" tracks in "<<events.size()
             <<" / "<<tree.GetEntries()<<" events.\n";
    return {};
}

const EventMatch& Selection::Step(int direction)
{
    position=(position+events.size()+direction)%events.size();
    return Current();
}

int Selection::NextTrack(int current,int direction) const
{
    const auto& tracks=Current().tracks;
    if (tracks.empty()) return -1;
    if (direction>0) {
        auto next=std::upper_bound(tracks.begin(),tracks.end(),current);
        return next==tracks.end()?tracks.front():*next;
    }
    auto next=std::lower_bound(tracks.begin(),tracks.end(),current);
    return next==tracks.begin()?tracks.back():*std::prev(next);
}

int TrackVotes::Group(int id) const
{
    if (id<0) return 3;
    for (size_t i=0;i<std::min<size_t>(2,contributors.size());++i)
        if (contributors[i].id==id) return i;
    return 2;
}

size_t TrackVotes::Focus() const
{
    // Center on a transition between the two leading owners nearest the midpoint.
    size_t best=owner.size()/2;
    int previous=-1, distance=int(owner.size());
    for (size_t i=0;i<owner.size();++i) {
        int group=Group(owner[i]);
        if (group>1) continue;
        int d=std::abs(int(i)-int(owner.size()/2));
        if (previous>=0 && previous!=group && d<distance) { best=i; distance=d; }
        previous=group;
    }
    return best;
}

bool VoteReader::Available(TTree& tree)
{
    for (auto key:{"clusterOwnerID","clusterLayer","trackClusterOwnerID","trackElectronOwnerID",
                   "SmearedTPCownerOffset","SmearedTPCownerTrackID","SmearedTPCownerNElectrons",
                   "G4TrackID","G4TrackPDG","G4TrackParentID","G4TrackPrimaryID","G4TrackCreatorProcess"})
        if (!tree.GetBranch(key)) return false;
    return true;
}

std::vector<TrackVotes> VoteReader::Read(const std::vector<int>& hitCluster,const std::vector<int>& clusterTrack,
                             const std::vector<int>& indices,const std::vector<int>& counts)
{
    std::vector<TrackVotes> result(counts.size());
    std::vector<std::map<int,Contributor>> totals(counts.size());
    size_t k=0;
    for (size_t t=0;t<counts.size();++t) {
        auto& v=result[t];
        v.clusterID=byCluster->at(t);
        v.electronID=byElectron->at(t);
        for (int j=0;j<counts[t];++j) {
            const int c=indices.at(k++), winner=cluster->at(c);
            v.owner.push_back(winner);
            v.layer.push_back(layer->at(c));
            if (winner>0) ++totals[t][winner].clusters;
        }
    }
    for (size_t h=0;h<hitCluster.size();++h) {
        const int t=clusterTrack.at(hitCluster[h]);
        if (t<0) continue;
        for (int i=offset->at(h);i<offset->at(h+1);++i)
            totals.at(t)[id->at(i)].electrons+=electrons->at(i);
    }
    std::map<int,size_t> lookup;
    for (size_t i=0;i<truth->size();++i) lookup[truth->at(i)]=i;
    for (size_t t=0;t<counts.size();++t) {
        auto& list=result[t].contributors;
        for (auto& [key,value]:totals[t]) {
            const size_t j=lookup.at(key);
            value.id=key;
            value.pdg=pdg->at(j);
            value.parent=parent->at(j);
            value.primary=primary->at(j);
            value.process=process->at(j);
            list.push_back(value);
        }
        std::stable_sort(list.begin(),list.end(),[](const Contributor& a,const Contributor& b) {
            if (a.clusters!=b.clusters) return a.clusters>b.clusters;
            return a.electrons>b.electrons;
        });
    }
    return result;
}
}
