#include "../include/ClusterView.hh"
#include "../include/TPCEventIO.hh"
#include "../include/TPCKalmanReader.hh"
#include "../../include/LAMPSPadGeometry.hh"
#include "../include/TPCDisplayHelix.hh"
#include "../include/TPCDisplaySelection.hh"
#include "../include/LAMPSTOFDisplay.hh"
#include "Buttons.h"
#include "TButton.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TExec.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH2Poly.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMarker.h"
#include "TNamed.h"
#include "TROOT.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <functional>
#include <list>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

namespace tpc_view {
using D = std::vector<double>;
using I = std::vector<int>;

struct Track {
    Helix helix;
    std::string method, status;
    std::vector<Point> points;
    D arc;
    double energy, dedx, chi2 = 0.;
    bool fitted=false;
    double length=0.;
    bool genfit = false;
    double correctedP = TPCKalmanResult::missing;
    int ndf = 0;
};

struct Event {
    Long64_t entry=0, entries=0;
    int id=0;
    std::string file;
    TPCHitClustering policy;
    bool smeared=false, hasRaw=false, hasOwnership=false;
    D x,y,z,energy,cx,cy,cz,rx,ry;
    I sector,layer,row,charge,cluster,owner,clusterLayer;
    std::vector<Track> tracks;
    std::vector<TrackVotes> votes;
    // Pre-refit track geometry only. Both stages share the same hit data.
    std::vector<Track> initial;
    I initialOwner;
    lamps_tof::Event tof;
};

void Check(bool ok, const std::string& message)
{
    if (!ok) throw std::runtime_error(message);
}

// Older tracking files can use the matching simulation for overlays.
// Check the event and pad samples before displaying anything from that file.
bool ReadGeant4(Event& e, const std::string& path)
{
    if (!std::filesystem::is_regular_file(path)) return false;
    std::unique_ptr<TFile> file(TFile::Open(path.c_str(),"READ"));
    auto* tree=file && !file->IsZombie() ? file->Get<TTree>("tree") : nullptr;
    if (!tree || tree->GetEntries()!=e.entries || !tree->GetBranch("TPCrawX")) return false;
    TTreeReader r(tree);
    auto tof=lamps_tof::Reader::Bind(*tree,r);
    TTreeReaderValue<int> id(r,"eventID");
    TTreeReaderValue<D> rx(r,"TPCrawX"), ry(r,"TPCrawY");
    const std::string prefix=e.smeared ? "SmearedTPC" : "TPC";
    TTreeReaderValue<D> x(r,(prefix+"x").c_str()), y(r,(prefix+"y").c_str()),
                        z(r,(prefix+"z").c_str()), edep(r,(prefix+"edep").c_str());
    if (r.SetEntry(e.entry)!=TTreeReader::kEntryValid || *id!=e.id ||
        *x!=e.x || *y!=e.y || *z!=e.z || *edep!=e.energy || rx->size()!=ry->size()) return false;
    if (tof) e.tof=tof->Read();
    e.rx=*rx;
    e.ry=*ry;
    return true;
}

Event Load(const std::string& name, Long64_t entry, const std::string& rawFile)
{
    namespace fs=std::filesystem;
    TDirectory::TContext ctx;
    std::unique_ptr<TFile> f(TFile::Open(name.c_str(),"READ"));
    auto* tree=f && !f->IsZombie() ? f->Get<TTree>("tree") : nullptr;
    Check(tree && tree->GetBranch("helix_cx"),"Expected a TPCTracking output file");
    Event e;
    e.file=name;
    e.hasOwnership=tree->GetBranch("trackClusterOwnerID")!=nullptr;
    e.entries=tree->GetEntries();
    Check(entry>=0 && entry<e.entries,"Entry outside the tracked tree");
    e.entry=entry;
    auto* config=f->Get<TNamed>("tracking");
    Check(config,"Missing tracking metadata");
    e.smeared=std::string(config->GetTitle()).find("source=SmearedTPC")!=std::string::npos;
    std::istringstream options(config->GetTitle());
    for (std::string token;options>>token;) {
        if (token.rfind("maxZSpan=",0)==0) e.policy.maxZSpan=std::stod(token.substr(9));
        if (token.rfind("padSigmaZ=",0)==0) e.policy.padSigmaZ=std::stod(token.substr(10));
        if (token.rfind("crossSectors=",0)==0) e.policy.crossSectors=token.substr(13)!="0";
    }
    TTreeReader reader(tree);
    std::unique_ptr<VoteReader> votes;
    if (VoteReader::Available(*tree)) votes.reset(new VoteReader{reader});
    auto tof=lamps_tof::Reader::Bind(*tree,reader);
    std::unique_ptr<TTreeReaderValue<D>> rawX,rawY;
    if (tree->GetBranch("TPCrawX") && tree->GetBranch("TPCrawY")) {
        rawX=std::make_unique<TTreeReaderValue<D>>(reader,"TPCrawX");
        rawY=std::make_unique<TTreeReaderValue<D>>(reader,"TPCrawY");
    }
    TTreeReaderValue<int> id(reader,"eventID");
    TTreeReaderValue<D> x(reader,"hitX"),y(reader,"hitY"),z(reader,"hitZ"),energy(reader,"hitEdep"),
        cx(reader,"clusterX"),cy(reader,"clusterY"),cz(reader,"clusterZ"),
        hx(reader,"helix_cx"),hy(reader,"helix_cy"),hr(reader,"helix_r"),phi(reader,"helix_phi0"),
        z0(reader,"helix_z0"),pitch(reader,"helix_dz"),edep(reader,"trackEdep"),dedx(reader,"trackdEdx");
    TTreeReaderValue<I> sector(reader,"hitSector"),layer(reader,"hitLayer"),row(reader,"hitRow"),
        charge(reader,"hitNElectrons"),cluster(reader,"hitCluster"),owner(reader,"clusterTrack"),
        counts(reader,"trackNClusters"),indices(reader,"trackClusterIndices"),
        fitted(reader,"trackFitted"),sense(reader,"helix_sense");
    TTreeReaderValue<std::vector<std::string>> methods(reader,"trackMethod");
    TPCKalmanReader kalman(reader);
    TTreeReaderValue<D> chi2(reader,"trackChi2");
    // Older display files without propagation metadata still support browsing.
    std::unique_ptr<TTreeReaderValue<D>> length;
    std::unique_ptr<TTreeReaderValue<I>> clusterLayer;
    if (tree->GetBranch("trackLength")) length=std::make_unique<TTreeReaderValue<D>>(reader,"trackLength");
    if (tree->GetBranch("clusterLayer")) clusterLayer=std::make_unique<TTreeReaderValue<I>>(reader,"clusterLayer");
    std::unique_ptr<TTreeReaderValue<I>> ndf;
    if (tree->GetBranch("trackNdf")) ndf = std::make_unique<TTreeReaderValue<I>>(reader,"trackNdf");
    Check(reader.SetEntry(entry)==TTreeReader::kEntryValid,"Cannot read tracking branches");
    e.id=*id;
    if (tof) e.tof=tof->Read();
    if (rawX && (**rawX).size()==(**rawY).size()) {
        e.rx=**rawX;
        e.ry=**rawY;
        e.hasRaw=true;
    }
    e.x=*x; e.y=*y; e.z=*z; e.energy=*energy;
    e.cx=*cx; e.cy=*cy; e.cz=*cz;
    e.sector=*sector; e.layer=*layer; e.row=*row; e.charge=*charge;
    e.cluster=*cluster; e.owner=*owner;
    if (clusterLayer) e.clusterLayer=**clusterLayer;
    for (auto n : {y->size(),z->size(),energy->size(),sector->size(),layer->size(),
                   row->size(),charge->size(),cluster->size()})
        Check(n==x->size(),"Inconsistent pad data");
    Check(cx->size()==cy->size() && cx->size()==cz->size() && cx->size()==owner->size(),
          "Inconsistent cluster data");
    for (int i : e.cluster) Check(i>=0 && size_t(i)<e.cx.size(),"Invalid pad link");
    for (int i : e.owner) Check(i==-1 || (i>=0 && size_t(i)<counts->size()),"Invalid track link");
    size_t k=0;
    for (size_t i=0;i<counts->size();++i) {
        Track t;
        t.helix={hx->at(i),hy->at(i),hr->at(i),phi->at(i),z0->at(i),pitch->at(i),sense->at(i)};
        t.method=methods->at(i);
        t.energy=edep->at(i);
        t.dedx=dedx->at(i);
        Check(counts->at(i)>=2 && t.helix.radius>0. && std::abs(t.helix.sense)==1,"Invalid helix");
        for (int j=0;j<counts->at(i);++j) {
            const auto c=indices->at(k++);
            Check(owner->at(c)==int(i),"Inconsistent track membership");
            t.points.push_back({cx->at(c),cy->at(c),cz->at(c)});
        }
        t.fitted=fitted->at(i);
        if (length) t.length=(**length).at(i);
        if (t.fitted) {
            t.status="Stored fit";
            t.chi2=chi2->at(i);
            t.genfit=kalman.IsGenfit();
            t.correctedP=kalman.Momentum(i);
            if (ndf) t.ndf=(**ndf).at(i);
        } else if (ndf) {
            t.status="Seed";
        } else {
            t.status=t.helix.FitForDisplay(t.points) ? "Display fit" : "Seed";
        }
        t.arc=t.helix.Arcs(t.points);
        e.tracks.push_back(std::move(t));
    }
    Check(k==indices->size(),"Inconsistent track lengths");
    if (votes) e.votes=votes->Read(e.cluster,e.owner,*indices,*counts);
    if (!rawFile.empty()) {
        e.hasRaw=ReadGeant4(e,rawFile);
        Check(e.hasRaw,"Geant4 file does not match this tracked event");
    } else if (auto* input=f->Get<TNamed>("input"); !rawX && !tof && input) {
        const fs::path path(input->GetTitle());
        const auto dir=fs::path(name).parent_path();
        for (const auto& candidate : {path,dir/path,dir/path.filename()}) {
            if (ReadGeant4(e,candidate.string())) { e.hasRaw=true; break; }
        }
    }
    if (!e.hasRaw) std::cerr<<"No raw-hit overlay available for this event.\n";
    return e;
}

using EventLoader = std::function<Event(Long64_t)>;
struct State {
    EventLoader load;
    Selection filter;
    Event event;
    int selected=-1, selectedTOF=-1;
    double x=0.,y=0.;
    bool visible[5]={true,true,true,true,true};
} view;

const TrackVotes* SelectedVotes(const State& view=tpc_view::view)
{
    if (!view.filter.Active() || view.selected<0 || view.event.votes.empty()) return nullptr;
    return &view.event.votes.at(view.selected);
}

struct Colors {
    int navy=TColor::GetColor("#142E47"), text=TColor::GetColor("#1B3851"),
        muted=TColor::GetColor("#506D83"), rule=TColor::GetColor("#CBDCE7"),
        raw=TColor::GetColor("#00788C"), pad=TColor::GetColor("#D8520F"),
        cluster=TColor::GetColor("#B41062"), fit=TColor::GetColor("#4928B7"),
        other=TColor::GetColor("#735CAF"), amber=TColor::GetColor("#FFCA65"),
        grid=TColor::GetColor("#A7BDCE"), highlight=TColor::GetColor("#94DCCD"),
        light=TColor::GetColor("#F0F6FA");
    int base[2]={TColor::GetColor("#EFF5F9"),TColor::GetColor("#DCE9F1")};
    int active[2]={TColor::GetColor("#D1E7F0"),TColor::GetColor("#BDDAE8")};
    int owners[4]={TColor::GetColor("#005FB8"),TColor::GetColor("#AB4100"),muted,kBlack};
};
constexpr double width=1600, height=830, zoomHalf=50.;

void Text(double x,double y,const char* s,int size,int color,int align=12,bool bold=false)
{
    TLatex label;
    label.SetTextAlign(align);
    label.SetTextFont(bold ? 63 : 43);
    label.SetTextSize(size);
    label.SetTextColor(color);
    label.DrawLatex(x,y,s)->SetBit(TObject::kCannotPick);
}

void Line(double x1,double y1,double x2,double y2,int color,int weight=1,int style=1)
{
    TLine l;
    l.SetLineColor(color);
    l.SetLineWidth(weight);
    l.SetLineStyle(style);
    l.DrawLine(x1,y1,x2,y2)->SetBit(TObject::kCannotPick);
}

void Graph(const D& x,const D& y,int color,int marker,double size,int style=1)
{
    if (x.empty()) return;
    auto* g=new TGraph(x.size(),x.data(),y.data());
    g->SetBit(TObject::kCanDelete);
    g->SetBit(TObject::kCannotPick);
    if (marker) {
        g->SetMarkerColor(color);
        g->SetMarkerStyle(marker);
        g->SetMarkerSize(size);
        g->Draw("P SAME");
    } else {
        g->SetLineColor(color);
        g->SetLineWidth(size);
        g->SetLineStyle(style);
        g->Draw("L SAME");
    }
}

void Axes(TH1* frame,const char* x,const char* y,const Colors& c)
{
    frame->GetXaxis()->SetTitle(x);
    frame->GetYaxis()->SetTitle(y);
    for (auto* a : {frame->GetXaxis(),frame->GetYaxis()}) {
        a->SetTitleFont(43); a->SetLabelFont(43);
        a->SetTitleSize(16); a->SetLabelSize(14);
        a->SetNdivisions(505); a->SetTickLength(.012);
        a->SetLabelColor(c.muted); a->SetTitleColor(c.text);
        a->SetAxisColor(c.muted);
        a->CenterTitle();
    }
    frame->GetYaxis()->SetTitleOffset(1.55);
    frame->GetXaxis()->SetTitleOffset(1.35);
}

// Mark the same clusters in XY and in the longitudinal projection.
constexpr int ownerMarker[]={24,25,26,5};
void DrawOwners(const Colors& c,bool longitudinal,double size,const State& view=tpc_view::view)
{
    auto* votes=SelectedVotes(view);
    if (!votes || !view.visible[2]) return;
    const auto& t=view.event.tracks[view.selected];
    D a[4],b[4];
    for (size_t i=0;i<t.points.size();++i) {
        const int group=votes->Group(votes->owner[i]);
        a[group].push_back(longitudinal?t.arc[i]:t.points[i].x);
        b[group].push_back(longitudinal?t.points[i].z:t.points[i].y);
    }
    for (int i=0;i<4;++i) Graph(a[i],b[i],c.owners[i],ownerMarker[i],size);
}

void Plane(TPad* pad,bool zoom,const LAMPSPadAddress& hit,const Colors& c,
           const State& view=tpc_view::view,double half=zoomHalf)
{
    namespace lookup=lamps_pad;
    pad->cd();
    // Keep the full-plane polygons across clicks. Only the small window moves.
    auto* map=zoom ? nullptr : dynamic_cast<TH2Poly*>(pad->GetPrimitive("tpc_full"));
    if (map) pad->GetListOfPrimitives()->Remove(map);
    pad->Clear();
    const double x=zoom ? view.x : 0., y=zoom ? view.y : 0., r=zoom ? half : lamps_tof::extent;
    const bool reuse=map!=nullptr;
    if (!map) {
        map=new TH2Poly(zoom ? "tpc_near" : "tpc_full","",x-r,x+r,y-r,y+r);
        map->SetDirectory(nullptr);
        map->SetStats(false);
        map->SetBit(TObject::kCanDelete);
        map->SetBit(TObject::kCannotPick);
        map->ChangePartition(zoom ? 16 : 90,zoom ? 16 : 90);
        Axes(map,"X (mm)","Y (mm)",c);
    }
    TIter bins(reuse ? map->GetBins() : nullptr);
    for (int sector=1;sector<=lookup::nSectors;++sector) {
        const auto d=lookup::axis[sector-1];
        for (const auto& cell : lookup::table().cells) for (int sign : {-1,1}) {
            const auto address=cell.address(sector,sign);
            const bool same=sector==hit.sector && address.layer==hit.layer;
            const bool chosen=same && address.row==hit.row;
            const int fill=chosen ? c.amber : same ? c.highlight :
                (sector==hit.sector && !zoom ? c.active : c.base)[cell.layer%2];
            TGraph* polygon=nullptr;
            if (reuse) {
                polygon=static_cast<TGraph*>(static_cast<TH2PolyBin*>(bins())->GetPolygon());
            } else {
                const double u=cell.nominal.y*d.x+sign*cell.nominal.x*d.y;
                const double v=cell.nominal.y*d.y-sign*cell.nominal.x*d.x;
                if (zoom && (std::abs(u-x)>r+20. || std::abs(v-y)>r+20.)) continue;
                double a[6],b[6];
                int n=0;
                for (auto p : cell.vertices) {
                    a[n]=p.y*d.x+sign*p.x*d.y;
                    b[n]=p.y*d.y-sign*p.x*d.x;
                    ++n;
                }
                if (*std::max_element(a,a+n)<x-r || *std::min_element(a,a+n)>x+r ||
                    *std::max_element(b,b+n)<y-r || *std::min_element(b,b+n)>y+r) continue;
                a[n]=a[0]; b[n]=b[0];
                polygon=new TGraph(n+1,a,b);
                polygon->SetFillStyle(1001);
                map->SetBinContent(map->AddBin(polygon),address.planeBin());
            }
            polygon->SetLineColor(zoom ? c.grid : fill);
            polygon->SetFillColor(fill);
        }
    }
    if (map->GetBins() && !map->GetBins()->IsEmpty()) map->Draw(zoom ? "FL" : "F");
    else {
        delete map;
        Axes(pad->DrawFrame(x-r,y-r,x+r,y+r),"X (mm)","Y (mm)",c);
    }
    if (view.visible[4]) lamps_tof::DrawBars(view.event.tof,x,y,r);
    if (!zoom) {
        for (int i=0;i<lookup::nSectors;++i) {
            const auto d=lookup::axis[i];
            Text(539*d.x,539*d.y,Form("S%d",i+1),15,c.muted,22,true);
        }
        const double a=view.x-half,b=view.x+half,u=view.y-half,v=view.y+half;
        Graph({a,b,b,a,a},{u,u,v,v,u},c.fit,0,2);
    }
    const auto& e=view.event;
    auto points=[&](const D& px,const D& py,int color,int shape,double size) {
        if (!zoom) { Graph(px,py,color,shape,size); return; }
        D a,b;
        for (size_t i=0;i<px.size();++i) {
            if (std::abs(px[i]-x)>r || std::abs(py[i]-y)>r) continue;
            a.push_back(px[i]); b.push_back(py[i]);
        }
        Graph(a,b,color,shape,size);
    };
    auto curves=[&]() {
        if (!view.visible[3]) return;
        for (int pass=0;pass<2;++pass) for (size_t i=0;i<e.tracks.size();++i) {
            const bool selected=int(i)==view.selected;
            if (selected!=bool(pass)) continue;
            const auto& t=e.tracks[i];
            D a,b;
            for (int j=0;j<=400;++j) {
                const double s=t.arc.front()+(t.arc.back()-t.arc.front())*j/400.;
                const auto p=t.helix.At(s);
                a.push_back(p.x); b.push_back(p.y);
            }
            Graph(a,b,selected ? c.fit : c.other,0,selected ? 3 : 2,t.status=="Seed" ? 2 : 1);
        }
    };
    // On the full plane dense markers would hide the helix. In the zoom
    // draw markers last so individual measurements stay visible.
    if (zoom) curves();
    if (view.visible[0]) points(e.rx,e.ry,c.raw,20,zoom ? .88 : .44);
    if (view.visible[1]) points(e.x,e.y,c.pad,24,zoom ? 1.65 : .67);
    if (view.visible[2]) points(e.cx,e.cy,c.cluster,33,zoom ? 1.55 : .82);
    if (!zoom) curves();
    DrawOwners(c,false,zoom ? 2.45 : 1.28,view);
    if (view.visible[4]) lamps_tof::DrawHits(e.tof,x,y,r);
    pad->RedrawAxis();
    pad->Modified();
}

void Longitudinal(TPad* pad,const Colors& c)
{
    pad->cd();
    pad->Clear();
    if (view.selected<0) { pad->Modified(); return; }
    const auto& t=view.event.tracks[view.selected];
    const auto ends=std::minmax_element(t.arc.begin(),t.arc.end());
    const double lo=*ends.first,hi=*ends.second,dx=std::max(1.,.05*(hi-lo));
    const double z1=t.helix.At(lo).z, z2=t.helix.At(hi).z;
    D z;
    for (const auto& p : t.points) z.push_back(p.z);
    const double a=std::min({z1,z2,*std::min_element(z.begin(),z.end())});
    const double b=std::max({z1,z2,*std::max_element(z.begin(),z.end())});
    const double dy=std::max(2.,.10*(b-a));
    auto* frame=pad->DrawFrame(lo-dx,a-dy,hi+dx,b+dy);
    Axes(frame,"Transverse arc (mm)","Z (mm)",c);
    frame->GetYaxis()->SetTitleOffset(1.8);
    if (view.visible[3]) Line(lo,z1,hi,z2,c.fit,2,t.status=="Seed" ? 2 : 1);
    if (view.visible[2]) Graph(t.arc,z,c.cluster,33,1.);
    DrawOwners(c,true,1.45);
    pad->Modified();
}

void Metric(double y,const char* name,const char* value,const Colors& c)
{
    Text(1281,y,name,16,c.muted);
    Text(1575,y,value,17,c.text,32,true);
}

std::string Species(int pdg)
{
    switch (pdg) {
        case 2212: return "p";
        case 211: return "#pi^{+}";
        case -211: return "#pi^{-}";
        case 13: return "#mu^{-}";
        case -13: return "#mu^{+}";
        case 11: return "e^{-}";
        case -11: return "e^{+}";
        default: return pdg>=1000000000 ? "ion" : std::to_string(pdg);
    }
}

void VoteInfo(const TrackVotes& votes,const Colors& c)
{
    const auto& list=votes.contributors;
    const auto winner=[](int id){return id<0 ? "unresolved" : "ID "+std::to_string(id);};
    Text(1281,248,("Clusters  "+winner(votes.clusterID)).c_str(),17,c.navy,12,true);
    Text(1575,248,("e^{-}  "+winner(votes.electronID)).c_str(),16,c.navy,32,true);
    Text(1304,216,"Geant4 ID",15,c.muted);
    Text(1473,216,"Clusters",15,c.muted,32);
    Text(1575,216,"Electrons",15,c.muted,32);
    for (size_t i=0;i<std::min<size_t>(2,list.size());++i) {
        const auto& a=list[i];
        const int y=186-30*i,ink=c.owners[i];
        TMarker m(1290,y,ownerMarker[i]);
        m.SetMarkerColor(ink);
        m.SetMarkerSize(1.4);
        m.DrawClone();
        Text(1304,y,Form("%d   %s",a.id,Species(a.pdg).c_str()),17,ink,12,true);
        Text(1473,y,Form("%d",a.clusters),17,ink,32,true);
        Text(1575,y,Form("%lld",a.electrons),17,ink,32,true);
    }
    if (list.size()>=2) {
        const auto& a=list[0];
        const auto& b=list[1];
        const Contributor* child=a.parent==b.id ? &a : b.parent==a.id ? &b : nullptr;
        if (child)
            Text(1281,115,Form("%s    %d #rightarrow %d",child->process.c_str(),child->parent,child->id),17,c.text);
        else if (a.primary==b.primary)
            Text(1281,115,Form("Shared primary ID %d",a.primary),17,c.text);
        else Text(1281,115,Form("Different primaries   %d and %d",a.primary,b.primary),17,c.text);
    }
}

void Info(TPad* pad,const LAMPSPadAddress& address,const Colors& c)
{
    pad->cd();
    pad->Clear();
    pad->Range(0,0,width,height);
    const auto& e=view.event;
    Text(33,728,"TPC and time of flight",23,c.navy,12,true);
    Text(610,728,Form("%zu tracks",e.tracks.size()),18,c.muted,32);
    const bool inspectTOF=view.visible[4] && view.selectedTOF>=0;
    const auto* votes=SelectedVotes();
    Text(654,728,inspectTOF ? "TOF detail" : votes ? "Cluster ownership" : "Pad detail",23,c.navy,12,true);
    Text(1234,728,"100 #times 100 mm",18,c.muted,32);
    Line(1253,95,1253,742,c.rule);
    if (view.selected>=0) {
        const auto& t=e.tracks[view.selected];
        const auto& h=t.helix;
        Text(1281,728,Form("Track %d",view.selected),23,c.navy,12,true);
        Text(1575,728,std::isfinite(t.correctedP) ? Form("%s %.3f GeV/c",t.genfit ? "GenFit" : "KF",t.correctedP) :
             t.status.c_str(),18,c.fit,32,true);
        Text(1281,693,t.method.c_str(),17,c.muted);
        Text(1575,693,Form("%zu clusters",t.points.size()),17,c.muted,32);
        Metric(659,"Radius",Form("%.2f mm",h.radius),c);
        Metric(631,"Pitch",Form("%.2f#circ",h.pitch*180./std::acos(-1.)),c);
        Metric(603,"Z_{0}",Form("%.2f mm",h.z0),c);
        Metric(575,"Energy",Form("%.2f keV",t.energy/1000.),c);
        Metric(547,"dE/dx",Form("%.1f eV/mm",t.dedx),c);
        if (t.ndf>0) Metric(519,"#chi^{2} / ndf",Form("%.2f / %d",t.chi2,t.ndf),c);
    } else Text(1281,728,"No track in event",22,c.muted,12,true);
    Line(1281,272,1575,272,c.rule);
    if (!votes || inspectTOF) {
        Text(1281,242,inspectTOF ? "Selected TOF hit" : "Selected pad",20,c.navy,12,true);
        Text(1281,108,Form("X  %.2f      Y  %.2f mm",view.x,view.y),16,c.muted);
    }
    if (inspectTOF) {
        const auto& h=e.tof.hits.at(view.selectedTOF);
        Text(1281,208,Form("%sTOF    Segment %d",h.detector?"F":"B",h.segment),
             17,lamps_tof::Color(h.detector),12,true);
        Text(1281,174,Form("%.3f ns",h.time),17,c.text);
        Text(1575,174,Form("%.3f MeV",h.edep/1.e6),17,c.text,32);
        Text(1281,143,Form("Geant4 ID %d",h.track),16,c.muted);
        Text(1575,143,Form("Z  %.2f mm",h.z),16,c.muted,32);
    } else if (votes) {
        VoteInfo(*votes,c);
    } else if (address.valid()) {
        Text(1281,208,Form("Sector %d     Layer %d     Row %+d",address.sector,address.layer,address.row),
             17,c.text,12,true);
        int samples=0, electrons=0;
        double energy=0.;
        for (size_t i=0;i<e.x.size();++i) {
            if (address.sector!=e.sector[i] || address.layer!=e.layer[i] || address.row!=e.row[i]) continue;
            ++samples;
            electrons+=e.charge[i];
            energy+=e.energy[i];
        }
        Text(1281,174,Form("Bin %d     %d pad hit%s",address.planeBin(),samples,samples==1?"":"s"),16,c.muted);
        Text(1281,143,Form("%.3f keV",energy/1000.),16,c.text);
        if (samples && electrons>=0) Text(1575,143,Form("%d electrons",electrons),16,c.text,32);
    } else Text(1281,208,"Outside active pads",17,c.muted);
    Line(25,80,1575,80,c.rule);
    const int colors[]={c.raw,c.pad,c.cluster,c.fit};
    const int markers[]={20,24,33};
    const double left[]={42.,235.,506.,702.};
    std::string names[]={
        e.hasRaw ? "Raw  "+std::to_string(e.rx.size()) : "Raw unavailable",
        std::string(e.smeared ? "Smeared pad hit  " : "Pad hit  ")+std::to_string(e.x.size()),
        "Cluster  "+std::to_string(e.cx.size()), "Helix"};
    for (int i=0;i<4;++i) {
        const int ink=view.visible[i]?colors[i]:c.muted;
        if (i==3) Line(left[i]-7,39,left[i]+14,39,ink,3);
        else {
            TMarker m(left[i],39,markers[i]);
            m.SetMarkerColor(ink); m.SetMarkerSize(i==0 ? 1.1 : 1.6);
            m.DrawClone();
        }
        Text(left[i]+24,39,(names[i]+(view.visible[i]?"":"  (off)")).c_str(),17,ink,12,true);
    }
    if (std::any_of(e.tracks.begin(),e.tracks.end(),[](const Track& t){return t.status=="Seed";})) {
        Line(856,39,887,39,c.other,2,2);
        Text(897,39,"Seed",17,c.other,12,true);
    }
    if (e.tof.available && view.visible[4]) {
        for (int det : {0,1}) {
            const double x=983+det*142;
            lamps_tof::Mark(det,x,39,1.3);
            Text(x+19,39,Form("%sTOF  %d",det?"F":"B",e.tof.count[det]),17,lamps_tof::Color(det),12,true);
        }
    } else Text(980,39,view.visible[4]?"TOF hits unavailable":"TOF  (off)",17,c.muted);
    Text(1575,39,votes ? "Top two owners by cluster votes" :
         e.tof.available && view.visible[4] ? "Click a pad or TOF hit to inspect" :
         "Click either map to inspect a pad",17,c.muted,32);
    pad->Modified();
}

TCanvas* Canvas()
{
    return dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsTracking"));
}

TPad* Panel(TCanvas* canvas,const char* name,double x,double y,double w,double h,int color)
{
    canvas->cd();
    auto* p=new TPad(name,"",x/width,y/height,(x+w)/width,(y+h)/height);
    p->SetFillColor(color);
    p->SetBorderMode(0);
    p->SetBit(TObject::kCanDelete);
    p->Draw();
    return p;
}

void Build(const Colors& c)
{
    auto* canvas=new TCanvas("lampsTracking","LAMPS TPC tracking",width,height);
    canvas->SetCanvasSize(width,height);
    canvas->SetFillColor(kWhite);
    Panel(canvas,"info",0,0,width,height,kWhite);
    Panel(canvas,"header",0,762,width,68,c.navy);
    for (bool detail : {false,true}) {
        auto* p=Panel(canvas,detail?"detail":"overview",detail?628:4,84,620,620,kWhite);
        p->SetMargin(60./620,12./620,56./620,16./620);
        p->SetTicks(1,1);
        p->AddExec("trackingClick","tpc_view::Click();");
    }
    auto* p=Panel(canvas,"longitudinal",1256,277,337,227,kWhite);
    p->SetMargin(.22,.052,.25,.065);
    if (!canvas->GetAutoExec()) canvas->ToggleAutoExec();
    canvas->cd();
    if (!gROOT->IsBatch()) {
        const char* labels[]={"Raw","Pad hits","Clusters","Helix","TOF","< Event","Event >","< Track","Track >","Inspect Z","Refit","Propagate"};
        for (int i=0;i<12;++i) {
            const double lo=649+i*77+(i>4?10:0);
            TString cmd=i==11 ? "tpc_view::Propagate()" : i==10 ? "tpc_view::Refit()" : i==9 ? "tpc_view::Inspect()" : i<5 ? Form("tpc_view::Toggle(%d)",i) :
                               Form("tpc_view::Move(%d,%d)",i<7 ? 0 : 1,i%2 ? -1 : 1);
            auto* button=new TButton(labels[i],cmd,lo/width,778./height,(lo+(i==11?86:72))/width,814./height);
            button->SetFillColor(i==9?c.highlight:c.light);
            button->SetTextColor(c.navy);
            button->SetTextSize(.39);
            button->SetBorderSize(0);
            button->Draw();
        }
    }
}

void ResetRefit();
void RefreshRefit();
void RefreshPropagation();

void Draw()
{
    const Colors c;
    if (!Canvas()) Build(c);
    auto* canvas=Canvas();
    auto pad=[&](const char* name){return static_cast<TPad*>(canvas->GetPrimitive(name));};
    const auto& e=view.event;
    if (!gROOT->IsBatch()) {
        // The same canvas can also be reused for a live preview without truth data.
        auto* button=canvas->GetPrimitive("ownershipFilter");
        if (e.hasOwnership && !button) {
            canvas->cd();
            auto* toggle=new TButton("Ties / All","tpc_view::ToggleFilter()",
                                     556./width,778./height,641./width,814./height);
            toggle->SetName("ownershipFilter");
            toggle->SetFillColor(c.amber);
            toggle->SetTextColor(c.navy);
            toggle->SetTextSize(.43);
            toggle->SetBorderSize(0);
            toggle->Draw();
        } else if (!e.hasOwnership && button) delete button;
    }
    const auto address=FindLAMPSPad(view.x,view.y);
    Info(pad("info"),address,c);
    auto* header=pad("header");
    header->cd();
    header->Clear();
    header->Range(0,0,width,68);
    Text(30,34,"LAMPS   /   TPC",24,kWhite,12,true);
    const auto& filter=view.filter;
    Text(240,filter.Active()?46:34,Form("Event %d     /     Entry %lld",e.id,e.entry),18,kWhite);
    if (filter.Active()) {
        const char* label=filter.condition=="ambiguous"?"Unresolved":filter.condition=="disagree"?"Disagreement":"Filtered";
        const auto& tracks=filter.Current().tracks;
        const auto it=std::find(tracks.begin(),tracks.end(),view.selected);
        const std::string status=tracks.empty()?"No tracks":it==tracks.end()?"Other track":
            "Match "+std::to_string(it-tracks.begin()+1)+"/"+std::to_string(tracks.size());
        Text(240,20,Form("%s    %zu of %zu    /    %s",label,filter.position+1,
                        filter.events.size(),status.c_str()),16,c.amber);
    }
    if (gROOT->IsBatch()) {
        int stored=0, preview=0, seeds=0;
        for (auto& t:e.tracks) {
            if (t.status=="Stored fit") ++stored;
            else if (t.status=="Display fit" || t.status=="Live fit") ++preview;
            else ++seeds;
        }
        Text(1575,34,Form("Stored fits   %d       Display fits   %d       Seed fallbacks   %d",
                           stored,preview,seeds),18,kWhite,32);
    }
    header->Modified();
    Plane(pad("overview"),false,address,c);
    Plane(pad("detail"),true,address,c);
    Longitudinal(pad("longitudinal"),c);
    canvas->cd();
    canvas->Modified();
    canvas->Update();
    RefreshRefit();
    RefreshPropagation();
}

void Select(int index)
{
    const auto& e=view.event;
    if (index<0 || index>=int(e.tracks.size())) {
        std::cerr<<"Track index outside this event.\n";
        return;
    }
    view.selected=index;
    view.selectedTOF=-1;
    const auto& t=e.tracks[index];
    const auto* votes=SelectedVotes();
    const auto& p=t.points[votes ? votes->Focus() : t.points.size()/2];
    view.x=p.x;
    view.y=p.y;
    Draw();
}

void Center(double x,double y,double hitRadius=15.)
{
    if (!std::isfinite(x) || !std::isfinite(y) ||
        std::max(std::abs(x),std::abs(y))>lamps_tof::extent) return;
    // A Geant4 ID is independent of the reconstructed track index.
    // A hit click centers the zoom without guessing a track association.
    view.selectedTOF=-1;
    const auto& hits=view.event.tof.hits;
    if (view.visible[4]) {
        for (size_t i=0; i<hits.size(); ++i) {
            const double d=std::hypot(hits[i].x-x,hits[i].y-y);
            if (d<hitRadius) { hitRadius=d; view.selectedTOF=i; }
        }
        if (view.selectedTOF>=0) {
            const auto& h=hits[view.selectedTOF];
            view.x=h.x;
            view.y=h.y;
            Draw();
            return;
        }
    }
    view.x=x;
    view.y=y;
    const auto& e=view.event;
    const auto pad=FindLAMPSPad(x,y);
    // Prefer an assigned sample on the clicked pad. Otherwise use a nearby cluster.
    double best=13.;
    for (size_t i=0;i<e.cx.size();++i) {
        const double distance=std::hypot(e.cx[i]-x,e.cy[i]-y);
        if (e.owner[i]>=0 && distance<best) { best=distance; view.selected=e.owner[i]; }
    }
    int most=-1;
    for (size_t i=0;i<e.x.size();++i) {
        const int track=e.owner[e.cluster[i]];
        if (track<0 || e.sector[i]!=pad.sector || e.layer[i]!=pad.layer || e.row[i]!=pad.row) continue;
        if (most<0 || e.energy[i]>e.energy[most]) { most=i; view.selected=track; }
    }
    Draw();
}

void Click()
{
    static bool moved=false;
    if (!gPad) return;
    const int code=gPad->GetEvent();
    if (code==kButton1Down) moved=false;
    if (code==kButton1Motion) moved=true;
    if (code!=kButton1Up || moved) return;
    const double x=gPad->AbsPixeltoX(gPad->GetEventX());
    const double y=gPad->AbsPixeltoY(gPad->GetEventY());
    if (x<gPad->GetUxmin() || x>gPad->GetUxmax() || y<gPad->GetUymin() || y>gPad->GetUymax()) return;
    TVirtualPad::TContext context;
    Center(x,y,std::string(gPad->GetName())=="detail" ? 1.5 : 15.);
}

void Toggle(int i)
{
    if (i<0 || i>4) return;
    view.visible[i]=!view.visible[i];
    Draw();
}

void Inspect()
{
    const auto& e=view.event;
    if (e.file.empty()) return;
    // Stored cluster IDs may predate the current clustering policy. Use
    // the same pad samples and ordering as the inspector when picking one.
    std::vector<TPCHit> hits;
    hits.reserve(e.x.size());
    for (size_t i=0;i<e.x.size();++i)
        hits.push_back({e.sector[i],e.layer[i],e.row[i],e.x[i],e.y[i],e.z[i],e.energy[i]});
    const auto groups=e.policy.Run(hits);
    int closest=-1;
    double distance=1.e30;
    for (size_t i=0;i<groups.size();++i) {
        const double d=std::hypot(groups[i].x-view.x,groups[i].y-view.y);
        if (d<distance) { closest=int(i); distance=d; }
    }
    try {
        pad_view::Open(e.file,e.entry,closest,e.policy.maxZSpan,e.policy.crossSectors,
                       e.smeared ? "smeared" : "unsmeared");
    } catch (const std::exception& ex) {
        std::cerr << "TPCClusterDiagnostics: " << ex.what() << std::endl;
    }
}

void Show(Event e,int track)
{
    if (track<0 || (track && track>=int(e.tracks.size())))
        throw std::out_of_range("Invalid zero-based track index");
    ResetRefit();
    view.event=std::move(e);
    view.selectedTOF=-1;
    const auto& data=view.event;
    if (!data.tracks.empty()) Select(track);
    else {
        view.selected=-1;
        view.x=data.x.empty() ? 0. : data.x[0];
        view.y=data.y.empty() ? 250. : data.y[0];
        Draw();
    }
}

void Open(EventLoader load,Long64_t entry,int track,Selection selection={})
{
    auto event=load(entry);
    view.load=std::move(load);
    view.filter=std::move(selection);
    Show(std::move(event),track);
}

void Show(const std::string& name,Long64_t entry,int track,const std::string& raw,Selection selection={})
{
    Open([name,raw](Long64_t i){ return Load(name,i,raw); },entry,track,std::move(selection));
}

void Filter(const std::string& condition="")
{
    if (!view.load) return;
    const auto& e=view.event;
    if (condition.empty() || condition=="all") {
        view.filter={};
        Draw();
        return;
    }
    TDirectory::TContext context;
    TFile file(e.file.c_str(),"READ");
    auto* tree=file.Get<TTree>("tree");
    if (!tree || !tree->GetBranch("helix_cx")) {
        std::cerr<<"Open a tracked file with DisplayTPC first.\n";
        return;
    }
    Selection selection;
    const auto error=selection.Scan(*tree,condition,e.entry);
    if (!error.empty()) { std::cerr<<error<<'\n'; return; }
    const auto& first=selection.Current();
    const int track=first.FirstTrack();
    auto event=view.load(first.entry);
    view.filter=std::move(selection);
    Show(std::move(event),track);
}

void ToggleFilter()
{
    Filter(view.filter.Active()?"":"ambiguous");
}

void Explain()
{
    const auto& e=view.event;
    if (view.selected<0 || e.votes.empty()) {
        std::cerr<<"No saved ownership data for this track.\n";
        return;
    }
    const auto& v=e.votes.at(view.selected);
    std::cout<<"Entry "<<e.entry<<"  event "<<e.id<<"  track "<<view.selected
             <<"  cluster winner "<<v.clusterID<<"  electron winner "<<v.electronID
             <<"  (-1 = unresolved)\nID\tPDG\tParent\tPrimary\tClusters  Electrons  Process\n";
    for (const auto& a:v.contributors)
        std::cout<<a.id<<'\t'<<a.pdg<<'\t'<<a.parent<<'\t'<<a.primary<<'\t'<<a.clusters
                 <<"         "<<a.electrons<<"         "<<a.process<<'\n';
    std::cout<<"Layer=Geant4 ID in track order:";
    for (size_t i=0;i<v.owner.size();++i) std::cout<<"  "<<v.layer[i]<<'='<<v.owner[i];
    std::cout<<'\n';
}

void Move(int byTrack,int direction)
{
    const auto& e=view.event;
    if (byTrack) {
        const int n=e.tracks.size();
        if (n) Select(view.filter.Active() ? view.filter.NextTrack(view.selected,direction)
                                          : (view.selected+direction+n)%n);
    } else if (e.entries) {
        try {
            if (view.filter.Active()) {
                const auto& match=view.filter.Step(direction);
                Show(view.load(match.entry),match.FirstTrack());
            } else Show(view.load((e.entry+direction+e.entries)%e.entries),0);
        } catch (const std::exception& ex) { std::cerr<<ex.what()<<'\n'; }
    }
}

void DisplayFits(const Event& e,const std::vector<TPCHelixTrack>& fits,
                 std::vector<Track>& tracks,I& owner)
{
    tracks.clear();
    owner.assign(e.cx.size(),-1);
    for (const auto& h : fits) {
        Track t;
        t.helix={h.helix_cx,h.helix_cy,h.helix_r,h.phi0,h.helix_z0,h.helix_dz,h.sense};
        t.method=h.method;
        t.fitted=h.fitted;
        t.length=h.length;
        t.status=h.fitted ? "Live fit" : "Seed";
        t.genfit=std::isfinite(h.genfitP);
        t.correctedP=t.genfit ? h.genfitP : h.kalman.momentum;
        t.energy=h.edep; t.dedx=h.dEdx; t.chi2=h.chi2; t.ndf=h.ndf;
        for (int j : h.clusterIndices) {
            owner.at(j)=int(tracks.size());
            t.points.push_back({e.cx[j],e.cy[j],e.cz[j]});
        }
        t.arc=t.helix.Arcs(t.points);
        tracks.push_back(std::move(t));
    }
}

// Lazily reconstruct only requested entries. Revisit recently viewed events
// without rerunning pattern recognition or keeping an entire run in memory.
EventLoader Buffered(EventLoader load,size_t capacity)
{
    Check(capacity>0,"The event buffer must hold at least one entry");
    return [load=std::move(load),capacity,cache=std::list<Event>{}](Long64_t i) mutable {
        const auto found=std::find_if(cache.begin(),cache.end(),[i](const Event& e){return e.entry==i;});
        if (found!=cache.end()) cache.splice(cache.begin(),cache,found);
        else {
            cache.push_front(load(i));
            if (cache.size()>capacity) cache.pop_back();
        }
        return cache.front();
    };
}

void Preview(const std::string& input,const TPCAnalysisManager& manager,const std::string& source,
             Long64_t entry,int track,size_t capacity)
{
    TDirectory::TContext context;
    std::shared_ptr<TFile> file(TFile::Open(input.c_str(),"READ"));
    auto* tree=file && !file->IsZombie() ? file->Get<TTree>("tree") : nullptr;
    if (!tree || !tree->GetBranch("eventID") || !tree->GetEntries()) {
        throw std::runtime_error("No Geant4 events to display in "+input);
    }
    const auto prefix=tpc_io::PadPrefix(*tree,source);
    auto load=[file,tree,prefix,input,manager](Long64_t i) {
        std::cout<<"Reconstructing entry "<<i<<std::endl;
        TDirectory::TContext context;
        tpc_io::PadReader reader(tree,prefix);
        auto overlay=lamps_tof::Reader::Bind(*tree,reader.reader);
        std::unique_ptr<TTreeReaderValue<D>> rawX,rawY;
        if (tree->GetBranch("TPCrawX") && tree->GetBranch("TPCrawY")) {
            rawX=std::make_unique<TTreeReaderValue<D>>(reader.reader,"TPCrawX");
            rawY=std::make_unique<TTreeReaderValue<D>>(reader.reader,"TPCrawY");
        }
#ifdef LAMPS_HAS_GENFIT
        tpc_performance::TOFMatcher::HitReader tof(reader.reader,*tree);
#endif
        auto event=reader.Read(i);
#ifdef LAMPS_HAS_GENFIT
        if (!manager.genfit.geometry.empty() && manager.genfit.useTOF && !manager.genfit.absPdg)
            event.tofHits=tof.Read();
#endif
        std::vector<TPCHelixTrack> initial;
        manager.Process(event,&initial);
        tpc_io::TrackedEvent row;
        row.Set(event,manager.fit);
        Event e;
        e.file=input;
        e.policy=manager.clustering;
        e.entry=i;
        e.entries=tree->GetEntries();
        e.id=event.eventID;
        e.smeared=prefix=="SmearedTPC";
        e.x=std::move(row.hitX); e.y=std::move(row.hitY); e.z=std::move(row.hitZ);
        e.energy=std::move(row.hitEdep); e.charge=std::move(row.hitNElectrons);
        e.sector=std::move(row.hitSector); e.layer=std::move(row.hitLayer); e.row=std::move(row.hitRow);
        e.cx=std::move(row.clusterX); e.cy=std::move(row.clusterY); e.cz=std::move(row.clusterZ);
        e.cluster=std::move(row.hitCluster);
        e.clusterLayer=std::move(row.clusterLayer);
        DisplayFits(e,event.tracks,e.tracks,e.owner);
        DisplayFits(e,initial,e.initial,e.initialOwner);
        if (overlay) e.tof=overlay->Read();
        if (rawX && (**rawX).size()==(**rawY).size()) {
            e.rx=**rawX;
            e.ry=**rawY;
            e.hasRaw=true;
        }
        return e;
    };
    Open(Buffered(std::move(load),capacity),entry,track);
}
} // namespace tpc_view
