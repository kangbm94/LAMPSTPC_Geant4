#include "../../include/LAMPSPadGeometry.hh"
#include "../include/TPCClusterStudy.hh"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

TPCClusterStudy::ChargeDistribution TPCClusterStudy::ChargeShares(
    const TPCHitCluster& cluster, const std::vector<TPCHit>& hits)
{
    // Multiple Z samples on one pad can belong to the same connected cluster.
    std::map<std::pair<int,int>,PadShare> pads;
    double electrons=0.;
    bool counted=true;
    for (int i:cluster.hitIndices) {
        const auto& hit=hits.at(i);
        counted &= hit.electrons>0;
        electrons+=hit.electrons;
    }
    const double total=counted ? electrons : cluster.edep;
    for (int i:cluster.hitIndices) {
        const auto& hit=hits.at(i);
        auto& pad=pads[{hit.sector,hit.row}];
        const auto d=lamps_pad::axis[hit.sector-1];
        pad.dx=(cluster.x-hit.x)*d.y-(cluster.y-hit.y)*d.x;
        pad.fraction+=counted ? hit.electrons : hit.edep;
    }
    ChargeDistribution result{counted,{}};
    result.pads.reserve(pads.size());
    for (const auto& item:pads) {
        const auto& pad=item.second;
        result.pads.push_back({pad.dx,pad.fraction/total});
    }
    return result;
}

TPCClusterStudy::Counts TPCClusterStudy::CountsAt(double span) const
{
    if (anchor<0) return {0,0};
    auto trial=policy;
    trial.maxZSpan=span;
    const auto groups=trial.Run(hits);
    for (const auto& group : groups) {
        const auto& ids=group.hitIndices;
        if (std::find(ids.begin(),ids.end(),anchor)!=ids.end())
            return {int(ids.size()),int(groups.size())};
    }
    throw std::logic_error("Anchor pad missing from trial clusters");
}

void TPCClusterStudy::Recluster()
{
    clusters=policy.Run(hits,&links);
    owner.assign(hits.size(),-1);
    int largest=-1;
    for (int id=0; id<int(clusters.size()); ++id) {
        for (int i : clusters[id].hitIndices) owner.at(i)=id;
        if (largest<0 || clusters[id].hitIndices.size()>clusters[largest].hitIndices.size()) largest=id;
    }
    repeats.clear();
    repeated.assign(clusters.size(),false);
    if (!padTracks.empty()) {
        if (padTracks.size()!=hits.size()) throw std::logic_error("Inconsistent pad track links");
        std::map<std::pair<int,int>,std::set<int>> grouped;
        for (size_t i=0;i<hits.size();++i)
            for (int id:padTracks[i]) if (id>=0) grouped[{id,hits[i].layer}].insert(owner[i]);
        for (const auto& [key,ids]:grouped) {
            if (ids.size()<2) continue;
            repeats.push_back({key.first,key.second,{ids.begin(),ids.end()}});
            for (int id:ids) repeated[id]=true;
        }
        std::stable_sort(repeats.begin(),repeats.end(),[](const Repeat& a,const Repeat& b){
            return a.ids.size()>b.ids.size();
        });
    }
    // Compare only same-layer samples on the same or adjacent columns. Keep
    // sector neighbors visible even when the trial policy forbids joining them.
    diagnostics.assign(clusters.size(),{});
    std::array<std::vector<int>,lamps_pad::nLayers> layers;
    for (int i=0;i<int(hits.size());++i) {
        const auto& h=hits[i];
        auto& a=diagnostics[owner[i]];
        a.span=std::max(a.span,h.z-hits[clusters[owner[i]].hitIndices.front()].z);
        auto& layer=layers.at(h.layer);
        for (int j:layer) {
            if (owner[i]==owner[j]) continue;
            auto& b=diagnostics[owner[j]];
            const double dz=std::abs(h.z-hits[j].z);
            if (dz>=a.gap && dz>=b.gap) continue;
            if (std::abs(TPCHitClustering::ColumnOffset(h,hits[j]))>1) continue;
            if (dz<a.gap) { a.gap=dz; a.neighbor=owner[j]; a.memberHit=i; a.otherHit=j; }
            if (dz<b.gap) { b.gap=dz; b.neighbor=owner[i]; b.memberHit=j; b.otherHit=i; }
        }
        layer.push_back(i);
    }
    if (clusters.empty()) {
        selected=seed=anchor=-1;
        nearby.clear();
        return;
    }
    const int keep=anchor;
    Select(keep<0 ? largest : owner.at(keep));
    if (keep>=0) anchor=keep;
}

void TPCClusterStudy::Select(int id)
{
    const auto& group=clusters.at(id);
    selected=id;
    anchor=seed=group.hitIndices.front(); // Lowest Z is a plotting reference only.
    int lo=0,hi=0;
    for (int i : group.hitIndices) {
        lo=std::min(lo,Offset(i));
        hi=std::max(hi,Offset(i));
    }
    // Do not apply a Z cut here. Rejected hits are the point of the comparison.
    nearby.clear();
    for (int i=0;i<int(hits.size());++i) {
        if (hits[i].layer!=group.layer) continue;
        const int col=Offset(i);
        if (col>=lo-6 && col<=hi+6) nearby.push_back(i);
    }
    std::sort(nearby.begin(),nearby.end(),[&](int a,int b) {
        if (Member(a)!=Member(b)) return Member(a);
        const int x=Offset(a),y=Offset(b);
        return x!=y ? x<y : hits[a].z<hits[b].z;
    });
}
