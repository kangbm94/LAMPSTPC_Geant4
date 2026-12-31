#include "../include/ClusterView.hh"
#include "../include/TPCEventIO.hh"
#include "TFile.h"
#include "TNamed.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <random>
#include <set>
#include <tuple>
#include <type_traits>

namespace pad_view::detail {
namespace {
using Ints=tpc_io::Ints;
using Reals=tpc_io::Reals;
using Indices=TTreeReaderValue<Ints>;
using Coordinates=TTreeReaderValue<Reals>;

// Bind before PadReader sets the entry. Electron contributors index the
// smeared raw centroid array, even when their electrons landed on other pads.
struct Sources {
    std::unique_ptr<Indices> ids,primary,n,index,sector,layer,row;
    std::unique_ptr<Coordinates> x,y,z,energy;
    std::unique_ptr<lamps_tof::Reader> bars;

    Sources(TTree& tree,TTreeReader& r,const std::string& prefix)
    {
        bars=lamps_tof::Reader::Bind(tree,r);
        auto bind=[&](auto& field,const std::string& key) {
            if (tree.GetBranch(key.c_str()))
                field=std::make_unique<typename std::decay_t<decltype(field)>::element_type>(r,key.c_str());
        };
        const auto raw=prefix+"raw";
        bind(x,raw+"X"); bind(y,raw+"Y"); bind(z,raw+"Z");
        bind(ids,raw+"TrackID"); bind(primary,"genTrackID");
        bind(n,prefix+"nRaw"); bind(index,prefix+"contributorIndex");
        if (!index) {
            bind(sector,raw+"Sector"); bind(layer,raw+"Layer");
            bind(row,raw+"Row"); bind(energy,raw+"Edep");
        }
    }

    bool Links(const std::vector<TPCHit>& hits,std::vector<Ints>& result)
    {
        if (!n || (**n).size()!=hits.size()) return false;
        using Pad=std::tuple<int,int,int>;
        std::map<Pad,Ints> samples;
        if (!index) {
            // Single-electron and unsmeared paths store consecutive groups
            // per pad in increasing Z, with their sizes in TPCnRaw.
            const auto count=(**ids).size();
            if (!sector || !layer || !row || !energy || (**sector).size()!=count ||
                (**layer).size()!=count || (**row).size()!=count || (**energy).size()!=count) return false;
            for (size_t i=0;i<count;++i)
                if ((**sector)[i]>0 && (**energy)[i]>0 && std::isfinite((**energy)[i]) && std::isfinite((**z)[i]))
                    samples[{(**sector)[i],(**layer)[i],(**row)[i]}].push_back(i);
            for (auto& [pad,v]:samples)
                std::sort(v.begin(),v.end(),[&](int a,int b){return (**z)[a]>(**z)[b];});
        }
        std::vector<Ints> links(hits.size());
        size_t cursor=0;
        for (size_t i=0;i<hits.size();++i) {
            const auto& h=hits[i];
            const int size=(**n)[i];
            if (size<=0) return false;
            auto& tracks=links[i];
            if (index) {
                if (cursor+size>(**index).size()) return false;
                for (int j=0;j<size;++j) {
                    int k=(**index)[cursor++];
                    if (k<0 || size_t(k)>=(**ids).size()) return false;
                    tracks.push_back((**ids)[k]);
                }
            } else {
                auto& v=samples[{h.sector,h.layer,h.row}];
                if (v.size()<size_t(size)) return false;
                double e=0.,wz=0.;
                for (int j=0;j<size;++j) {
                    int k=v.back();
                    v.pop_back();
                    e+=(**energy)[k];
                    wz+=(**energy)[k]*(**z)[k];
                    tracks.push_back((**ids)[k]);
                }
                if (std::abs(e-h.edep)>1.e-7*e || std::abs(wz/e-h.z)>1.e-6) return false;
            }
            std::sort(tracks.begin(),tracks.end());
            tracks.erase(std::unique(tracks.begin(),tracks.end()),tracks.end());
        }
        if (index && cursor!=(**index).size()) return false;
        for (const auto& entry:samples) if (!entry.second.empty()) return false;
        result=std::move(links);
        return true;
    }

    void Load(Inspector& view)
    {
        if (bars) view.tof=bars->Read();
        if (!x || !y || !z || (**x).size()!=(**y).size() || (**x).size()!=(**z).size()) return;
        view.hasRaw=true;
        view.rawX=**x; view.rawY=**y; view.rawZ=**z;
        if (!ids || (**ids).size()!=view.rawX.size()) return;
        if (Links(view.hits,view.padTracks)) view.hasLinks=view.mcLinks=true;
        if (view.prefix=="hit") return;
        std::map<int,std::vector<TrackPath::Point>> paths;
        for (size_t i=0;i<view.rawX.size();++i)
            paths[(**ids)[i]].push_back({view.rawX[i],view.rawY[i],view.rawZ[i]});
        if (primary) for (int t:**primary) {
            auto it=paths.find(t);
            if (it!=paths.end() && !it->second.empty()) view.tracks.push_back({t,std::move(it->second)});
        }
        if (view.tracks.empty()) for (auto& [t,path]:paths) view.tracks.push_back({t,std::move(path)});
    }
};

void LoadParent(Inspector& view,TFile& tracked,bool overlay=true)
{
    namespace fs=std::filesystem;
    auto* input=tracked.Get<TNamed>("input");
    auto* config=tracked.Get<TNamed>("tracking");
    if (!input || !config) return;
    const fs::path path=input->GetTitle(),dir=fs::path(view.file).parent_path();
    const std::string prefix=std::string(config->GetTitle()).find("source=SmearedTPC")!=std::string::npos
        ? "SmearedTPC" : "TPC";
    for (const auto& candidate:{path,dir/path,dir/path.filename()}) {
        if (!fs::is_regular_file(candidate)) continue;
        std::unique_ptr<TFile> parent(TFile::Open(candidate.c_str(),"READ"));
        auto* tree=parent && !parent->IsZombie() ? parent->Get<TTree>("tree") : nullptr;
        if (!tree || tree->GetEntries()!=view.entries || !tree->GetBranch("eventID") ||
            !tree->GetBranch((prefix+"rawX").c_str()) || !tree->GetBranch((prefix+"x").c_str())) continue;
        tpc_io::PadReader reader(tree,prefix);
        Sources src(*tree,reader.reader,prefix);
        const auto data=reader.Read(view.entry);
        auto same=[](const TPCHit& a,const TPCHit& b) {
            return a.sector==b.sector && a.layer==b.layer && a.row==b.row && a.x==b.x &&
                   a.y==b.y && a.z==b.z && a.edep==b.edep;
        };
        if (data.eventID!=view.event || !std::equal(data.hits.begin(),data.hits.end(),
            view.hits.begin(),view.hits.end(),same)) continue;
        view.simulation=candidate.string();
        if (overlay) src.Load(view);
        return;
    }
}
// Apply the same trial clustering and truth vote to both charge displays.
template<class Visitor>
bool VisitProtons(const Inspector& view,Long64_t first,Long64_t end,Visitor visit)
{
    TDirectory::TContext context;
    TFile file(view.file.c_str(),"READ");
    auto* tree=file.Get<TTree>("tree");
    if (!tree) throw std::runtime_error("Missing charge sample tree");
    const bool full=tree->GetBranch("G4TrackID") && tree->GetBranch("G4TrackPDG");
    if (!full && !(tree->GetBranch("genTrackID") && tree->GetBranch("genPDG"))) return false;
    tpc_io::PadReader reader(tree,view.prefix);
    auto* metadata=file.Get<TNamed>("tracking");
    const double plane=metadata ? TPCFitOptions::FromMetadata(metadata->GetTitle()).readoutZ
                                : TPCFitOptions{}.readoutZ;
    std::unique_ptr<TTreeReaderValue<double>> readout;
    if (tree->GetBranch("TPCReadoutZ"))
        readout=std::make_unique<TTreeReaderValue<double>>(reader.reader,"TPCReadoutZ");
    Indices ids(reader.reader,full ? "G4TrackID" : "genTrackID");
    Indices pdg(reader.reader,full ? "G4TrackPDG" : "genPDG");
    std::unique_ptr<Sources> raw;
    if (!reader.ownerOffset && view.prefix!="hit")
        raw=std::make_unique<Sources>(*tree,reader.reader,view.prefix);
    bool hasTruth=false;
    for (Long64_t entry=first;entry<end;++entry) {
        auto event=reader.Read(entry);
        if (ids->size()!=pdg->size() || ids->empty()) continue;
        std::set<int> protonIDs;
        for (size_t i=0;i<ids->size();++i)
            if ((*pdg)[i]==2212 && (*ids)[i]>0) protonIDs.insert((*ids)[i]);

        // Recompute the owner after trial cuts, since stored cluster IDs can change.
        event.clusters=view.policy.Run(event.hits);
        std::vector<Ints> links;
        if (!event.ownerOffset.empty()) event.Associate();
        else if (!raw || !raw->ids || !raw->z || (**raw->ids).size()!=(**raw->z).size() ||
                 !raw->Links(event.hits,links)) continue;
        hasTruth=true;
        for (size_t c=0;c<event.clusters.size();++c) {
            const auto& cluster=event.clusters[c];
            int owner=-1;
            if (!event.ownerOffset.empty()) owner=event.ownership.cluster.id.at(c);
            else {
                // Without electron votes, require agreement across all raw contributors.
                const auto& contributors=links.at(cluster.hitIndices.front());
                if (contributors.size()!=1) continue;
                owner=contributors.front();
                if (!std::all_of(cluster.hitIndices.begin(),cluster.hitIndices.end(),
                                 [&](int i){ return links.at(i)==contributors; })) continue;
            }
            if (!protonIDs.count(owner)) continue;
            visit(entry,event,c,readout ? **readout : plane);
        }
    }
    return hasTruth;
}
} // namespace

ChargeSample::ChargeSample(Long64_t start,const Inspector& view)
    : first(start),end(std::min(start+blockSize,view.entries)),policy(view.policy),
      protons(end-first)
{
    hasTruth=VisitProtons(view,first,end,[&](Long64_t entry,const TPCEvent& event,size_t c,double) {
        auto& flags=protons[entry-first];
        if (flags.empty()) flags.resize(event.clusters.size());
        flags[c]=true;
        const auto& cluster=event.clusters[c];
        if (!PassesZ(cluster)) return;
        const auto shares=TPCClusterStudy::ChargeShares(cluster,event.hits);
        if (!shares.IsShared()) return;
        if (shares.usesElectrons) hasCounts=true;
        else hasEnergy=true;
        Fill(shares);
    });
}

int DriftStudy::Interval(double distance)
{
    if (!std::isfinite(distance) || distance<0. || distance>width*intervals) return -1;
    return std::min(int(distance/width),intervals-1);
}

DriftStudy::DriftStudy(Long64_t start,const Inspector& view)
    : first(start),end(std::min(start+blockSize,view.entries)),policy(view.policy)
{
    std::array<std::vector<TPCClusterStudy::ChargeDistribution>,intervals> candidates;
    hasTruth=VisitProtons(view,first,end,[&](Long64_t,const TPCEvent& event,size_t c,double readout) {
        const auto& cluster=event.clusters[c];
        const int bin=Interval(std::abs(cluster.z-readout));
        if (bin<0 || cluster.hitIndices.size()<2) return;
        auto shares=TPCClusterStudy::ChargeShares(cluster,event.hits);
        if (shares.IsShared()) candidates[bin].push_back(std::move(shares));
    });
    // Do not let an empty interval erase the other panels in short input files.
    for (const auto& group:candidates)
        if (!group.empty() && (!perBin || group.size()<perBin)) perBin=group.size();
    std::mt19937 rng(seed);
    for (int i=0;i<intervals;++i) {
        auto& bin=bins[i];
        auto& group=candidates[i];
        bin.available=group.size();
        if (group.empty()) continue;
        std::shuffle(group.begin(),group.end(),rng);
        for (size_t j=0;j<perBin;++j) {
            const auto& shares=group[j];
            bin.Fill(shares);
            double peak=0.;
            for (const auto& pad:shares.pads) peak=std::max(peak,pad.fraction);
            bin.sumPeak+=peak;
            ++bin.used;
        }
    }
}

void Inspector::Read(Long64_t index,int id)
{
    TDirectory::TContext context;
    std::unique_ptr<TFile> f(TFile::Open(file.c_str(),"READ"));
    auto* tree=f && !f->IsZombie() ? f->Get<TTree>("tree") : nullptr;
    if (!tree || !tree->GetBranch("eventID")) throw std::runtime_error("Missing event tree in "+file);
    entries=tree->GetEntries();
    if (index<0 || index>=entries) throw std::out_of_range("Entry outside the input tree");
    if (tree->GetBranch("hitX")) prefix="hit";
    else if (prefix!="TPC" && prefix!="SmearedTPC") prefix=tpc_io::PadPrefix(*tree,prefix);
    tpc_io::PadReader reader(tree,prefix);
    std::unique_ptr<Sources> src;
    std::unique_ptr<Indices> counts,indices,hitCluster,clusterTrack;
    std::unique_ptr<Coordinates> cx,cy,cz;
    if (prefix!="hit") src=std::make_unique<Sources>(*tree,reader.reader,prefix);
    else if (tree->GetBranch("trackNClusters") && tree->GetBranch("trackClusterIndices")
             && tree->GetBranch("clusterX") && tree->GetBranch("clusterY") && tree->GetBranch("clusterZ")) {
        if (tree->GetBranch("TPCrawX") || tree->GetBranch("TOFDetector"))
            src=std::make_unique<Sources>(*tree,reader.reader,"TPC");
        counts=std::make_unique<Indices>(reader.reader,"trackNClusters");
        indices=std::make_unique<Indices>(reader.reader,"trackClusterIndices");
        cx=std::make_unique<Coordinates>(reader.reader,"clusterX");
        cy=std::make_unique<Coordinates>(reader.reader,"clusterY");
        cz=std::make_unique<Coordinates>(reader.reader,"clusterZ");
        if (tree->GetBranch("hitCluster") && tree->GetBranch("clusterTrack")) {
            hitCluster=std::make_unique<Indices>(reader.reader,"hitCluster");
            clusterTrack=std::make_unique<Indices>(reader.reader,"clusterTrack");
        }
    }
    auto data=reader.Read(index);
    entry=index;
    event=data.eventID;
    hits=std::move(data.hits);
    tof={};
    rawX.clear(); rawY.clear(); rawZ.clear();
    tracks.clear(); padTracks.clear();
    hasRaw=hasLinks=mcLinks=false;
    if (src) src->Load(*this);
    else LoadParent(*this,*f);
    if (!hasRaw && overlay==2) overlay=1;
    if (counts) {
        size_t k=0;
        for (int t=0;t<int((**counts).size());++t) {
            TrackPath path{t,{}};
            for (int j=0;j<(**counts)[t];++j) {
                const int i=(**indices).at(k++);
                path.points.push_back({(**cx).at(i),(**cy).at(i),(**cz).at(i)});
            }
            if (!path.points.empty()) tracks.push_back(std::move(path));
        }
        // A tracked electron-mode event stores the contributors in pad order.
        if (data.ownerOffset.size()==hits.size()+1 && data.ownerOffset.front()==0 &&
            data.ownerOffset.back()==int(data.ownerTrackID.size()) &&
            std::is_sorted(data.ownerOffset.begin(),data.ownerOffset.end())) {
            padTracks.resize(hits.size());
            for (size_t i=0;i<hits.size();++i)
                padTracks[i].assign(data.ownerTrackID.begin()+data.ownerOffset[i],
                                    data.ownerTrackID.begin()+data.ownerOffset[i+1]);
            hasLinks=mcLinks=true;
        }
        if (!hasLinks && hitCluster && (**hitCluster).size()==hits.size()) {
            padTracks.resize(hits.size());
            for (size_t i=0;i<hits.size();++i) {
                const int c=(**hitCluster)[i];
                if (c<0) continue;
                const int t=(**clusterTrack).at(c);
                if (t>=0) padTracks[i].push_back(t);
            }
            hasLinks=true;
        }
    }
    page=0;
    anchor=-1;
    Recluster();
    Rank();
    if (id>=0) Select(id);
    Center();
}

std::string SimulationFile()
{
    if (s.prefix!="hit") return s.file;
    if (s.simulation.empty()) {
        TFile tracked(s.file.c_str(),"READ");
        LoadParent(s,tracked,false);
    }
    return s.simulation;
}
} // namespace pad_view::detail
