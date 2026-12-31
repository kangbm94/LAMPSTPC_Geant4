#include "../include/ClusterView.hh"
#include "../include/TPCDisplayGeometry.hh"
#include "TH1.h"
#include "TLatex.h"
#include "TLine.h"
#include "TROOT.h"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace pad_view {
namespace detail {
void Inspector::Rank()
{
    listPage=0;
    order.clear();
    rowGroup.clear();
    if (mode==Repeats && !repeats.empty()) {
        for (int j=0;j<int(repeats.size());++j)
            for (int i:repeats[j].ids) {
                order.push_back(i);
                rowGroup.push_back(j);
            }
        return;
    }
    order.resize(clusters.size());
    std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](int i,int j) {
        const auto& a=diagnostics[i];
        const auto& b=diagnostics[j];
        if (mode==Gap && a.gap!=b.gap) return a.gap<b.gap;
        return a.span>b.span;
    });
}

TCanvas* EventCanvas()
{
    return dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsClusterEvent"));
}

namespace {
void BuildEvent(const Colors& c)
{
    auto* cv=new TCanvas("lampsClusterEvent","LAMPS TPC cluster monitor",W,H);
    cv->SetCanvasSize(W,H);
    cv->SetFillColor(kWhite);
    auto make=[&](const char* name,int x,int y,int w,int h,bool chart) {
        cv->cd();
        auto* p=new TPad(name,"",x/W,y/H,(x+w)/W,(y+h)/H);
        p->SetFillColor(kWhite);
        p->SetBit(TObject::kCanDelete);
        p->Draw();
        if (x) p->AddExec("chooseCluster","pad_view::Click();");
        if (chart) {
            p->SetMargin(63./w,21./w,50./h,15./h);
            p->SetTicks(1,1);
        }
    };
    make("eventSummary",0,0,W,H,false);
    make("eventXY",6,63,764,745,true);
    make("eventZR",790,482,796,320,true);
    make("eventZoom",790,49,390,371,true);
    make("eventList",1196,126,378,240,false);
    if (!cv->GetAutoExec()) cv->ToggleAutoExec();
    if (gROOT->IsBatch()) return;
    Button(cv,"Diffusion","pad_view::Diffusion()",548,867,100,c.band);
    Button(cv,"Charge","pad_view::Charge()",656,867,88,c.band);
    Button(cv,"< Event","pad_view::Move(-1,0)",754,867,82,c.faint);
    Button(cv,"Event >","pad_view::Move(1,0)",844,867,82,c.faint);
    Button(cv,"< Track","pad_view::MoveTrack(-1)",942,867,82,c.band);
    Button(cv,"Track >","pad_view::MoveTrack(1)",1032,867,82,c.band);
    Button(cv,"Overlay","pad_view::Overlay()",1130,867,80,c.faint);
    Button(cv,"-1 mm","pad_view::Adjust(-1)",1220,867,70,c.band);
    Button(cv,"+1 mm","pad_view::Adjust(1)",1298,867,70,c.band);
    Button(cv,"Sectors","pad_view::ToggleSectors()",1378,867,80,c.faint);
    Button(cv,"Inspect Z","pad_view::Inspect()",1468,867,106,c.band);
    Button(cv,"Change list","pad_view::Sort()",1196,41,155,c.band);
    Button(cv,"< Rows","pad_view::Browse(-1)",1360,41,102,c.faint);
    Button(cv,"Rows >","pad_view::Browse(1)",1472,41,102,c.faint);
}
TPad* EventPanel(const char* name)
{
    auto* p=static_cast<TPad*>(EventCanvas()->GetPrimitive(name));
    p->cd();
    p->Clear();
    return p;
}

struct Palette : Colors {
    int raw=TColor::GetColor("#45546C"), pad=TColor::GetColor("#1664C1"),
        cluster=TColor::GetColor("#00755F"), alert=TColor::GetColor("#D5123D"),
        halo=TColor::GetColor("#FFB1B4"), track=TColor::GetColor("#AD8CE9");
};
constexpr int rawMark=20,padMark=24,clusterMark=33,alertMark=25;

void EventSummary(const Palette& c)
{
    EventPanel("eventSummary")->Range(0,0,W,H);
    Box(0,850,W,H,c.navy);
    Text(27,885,"LAMPS   /   Cluster monitor",25,kWhite,12,true);
    Text(340,gROOT->IsBatch()?885:894,Form("Event %d    (%lld/%lld)",s.event,s.entry+1,s.entries),18,c.mint);
    const char* source=s.prefix=="hit"?"Tracked pads":s.prefix=="TPC"?"Unsmeared":"Smeared";
    if (gROOT->IsBatch()) Text(644,885,source,17,kWhite,32);
    else Text(525,867,source,14,kWhite,32);
    if (gROOT->IsBatch()) Text(1572,885,"TPC    /    Full event",19,kWhite,32);
    Text(26,822,"Transverse view",21,c.ink,12,true);
    const bool raw=s.hasRaw && (s.overlay&2), pads=s.overlay&1;
    Dot(242,822,raw?c.raw:c.other,rawMark,.95);
    Text(257,822,!s.hasRaw?"Raw hits unavailable":raw?Form("Raw hits  %zu",s.rawX.size()):"Raw hits off",16,raw?c.raw:c.muted,12,true);
    Dot(439,822,pads?c.pad:c.other,padMark,1.28);
    Text(454,822,pads?Form("Pad hits  %zu",s.hits.size()):"Pad hits off",16,pads?c.pad:c.muted,12,true);
    Dot(608,822,c.cluster,clusterMark,1.66);
    Text(623,822,Form("Clusters  %zu",s.clusters.size()),16,c.cluster,12,true);
    Text(809,822,"Longitudinal view",21,c.ink,12,true);
    Text(1573,822,Form("Pair |#DeltaZ| #leq %g mm    Cross-sector  %s",s.policy.maxZSpan,
         s.policy.crossSectors?"ON":"OFF"),17,c.ink,32);
    if (s.tof.available) {
        lamps_tof::Mark(0,998,822,.85);
        Text(1011,822,Form("BTOF %d",s.tof.count[0]),15,lamps_tof::Color(0));
        lamps_tof::Mark(1,1103,822,.85);
        Text(1116,822,Form("FTOF %d",s.tof.count[1]),15,lamps_tof::Color(1));
    }
    Line(779,25,779,831,c.line);
    Line(801,472,1573,472,c.line);
    Text(807,441,"Local XY",20,c.ink,12,true);
    if (s.InView()) Text(1161,441,Form("Cluster %d",s.selected),17,c.center,32,true);
    else Text(1161,441,"No cluster in view",15,c.muted,32);
    if (s.track>=0) Text(907,441,Form("%s %d  (%d/%zu)",s.prefix=="hit"?"Reco":"MC",
        s.tracks[s.track].id,s.track+1,s.tracks.size()),15,c.center,12,true);
    else if (s.InView()) Text(907,441,Form("%zu tracks",s.tracks.size()),15,c.muted);
    const bool repeated=!s.rowGroup.empty();
    const bool gap=s.mode==Inspector::Gap;
    Text(1196,441,repeated?"Same track and layer":gap?"Smallest Z gaps":"Widest Z spans",20,repeated?c.alert:c.ink,12,true);
    Text(1574,441,Form("%d / %d",s.listPage+1,std::max(1,(int(s.order.size())+listRows-1)/listRows)),16,c.muted,32);
    Text(1196,414,repeated?"Click a cluster to inspect its pad hits.":"Click a row to inspect. Distances in mm.",15,c.muted);
    Box(1196,366,1574,398,c.navy);
    if (repeated) {
        Text(1206,382,s.mcLinks?"MC ID":"Reco ID",14,kWhite);
        Text(1316,382,"Layer",14,kWhite,32);
        Text(1390,382,"Count",14,kWhite,32);
        Text(1470,382,"Cluster",14,kWhite,32);
        Text(1562,382,"Z (mm)",14,kWhite,32);
        Text(1196,103,"Count = distinct clusters for this track and layer",15,c.muted);
    } else {
        Text(1208,382,"ID",15,kWhite);
        Text(1313,382,"Layer",15,kWhite,32);
        Text(1368,382,"Hits",15,kWhite,32);
        Text(1458,382,"Z span",15,kWhite,32,!gap);
        Text(1556,382,"Z gap",15,kWhite,32,gap);
        Text(1196,103,"Gap to another cluster on same or adjacent pads",15,c.muted);
    }
    Dot(35,52,c.halo,20,1.95);

    Text(53,52,s.hasLinks?Form("Same %s track and layer, 2+ clusters  (%zu groups)",
         s.mcLinks?"MC":"reco",s.repeats.size()):"Track links unavailable",16,c.alert,12,true);
    Dot(486,52,c.center,24,1.85);
    Text(502,52,"Selection",16,c.center,12,true);
    Dot(615,52,c.track,20,1.5);
    Text(631,52,"Track focus",16,c.ink,12,true);
    Text(26,21,s.selected<0?"No pad hits in this event":"Click global XY to move the zoom. Click a local cluster or list row for diagnostics.",16,c.muted);
    Dot(819,21,c.alert,alertMark,1.55);
    Text(838,21,"Same track and layer, 2+ clusters",15,c.alert,12,true);
    Text(1174,21,"100 #times 100 mm",14,c.muted,32);
}

void List(const Palette& c)
{
    EventPanel("eventList")->Range(0,0,378,listRows);
    for (int row=0;row<listRows;++row) {
        const int k=s.listPage*listRows+row;
        if (k>=int(s.order.size())) break;
        const int i=s.order[k];
        const auto& g=s.clusters[i];
        const auto& d=s.diagnostics[i];
        const double y=listRows-row-.5;
        const bool selected=s.InView() && i==s.selected;
        if (!s.rowGroup.empty()) {
            const int j=s.rowGroup[k];
            const auto& group=s.repeats[j];
            if (selected || j%2==0) Box(0,y-.5,378,y+.5,selected?c.band:c.faint);
            Text(12,y,Form("%d",group.track),16,c.ink,12,true);
            Text(120,y,Form("%d",group.layer),16,c.ink,32);
            Text(194,y,Form("%zu",group.ids.size()),16,c.alert,32,true);
            Text(274,y,Form("%d",i),16,selected?c.center:c.ink,32,true);
            Text(366,y,Form("%.2f",g.z),16,c.ink,32);
            continue;
        }
        if (selected || row%2==0) Box(0,y-.5,378,y+.5,selected?c.band:c.faint);
        Text(12,y,Form("%d",i),16,selected?c.center:c.ink,12,true);
        Text(117,y,Form("%d",g.layer),16,c.ink,32);
        Text(172,y,Form("%zu",g.hitIndices.size()),16,c.ink,32);
        Text(262,y,Form("%.2f",d.span),16,s.repeated[i]?c.alert:c.cluster,32,true);
        Text(360,y,d.neighbor<0?"-":Form("%.2f",d.gap),16,c.ink,32,s.mode==Inspector::Gap);
    }
}

void Points(TGraph& graph,int color,int style,double size)
{
    if (!graph.GetN()) return;
    graph.SetMarkerColor(color);
    graph.SetMarkerStyle(style);
    graph.SetMarkerSize(size);
    graph.DrawClone("P SAME")->SetBit(TObject::kCannotPick);
}

void Projection(const Palette& c,bool zr,bool local)
{
    auto* p=EventPanel(zr?"eventZR":local?"eventZoom":"eventXY");
    const auto* focus=s.InView() ? &s.clusters[s.selected] : nullptr;
    const double x=s.zoomX,y=s.zoomY;
    const double extent=s.tof.available?lamps_tof::extent:560.;
    if (zr) {
        double zmax=s.tof.available?800.:620.;
        for (const auto& g:s.clusters) zmax=std::max(zmax,std::abs(g.z)+5.);
        Axes(p,-zmax,0,zmax,extent,"Z (mm)","Radius (mm)",c);
        for (int r=100;r<extent;r+=100) Line(-zmax,r,zmax,r,c.line,3);
        for (int z=-600;z<=600;z+=200) Line(z,0,z,extent,c.line,3);
    } else if (local) {
        Axes(p,x-halfZoom,y-halfZoom,x+halfZoom,y+halfZoom,"X (mm)","Y (mm)",c);
        const int edge=TColor::GetColor("#B4C5D4");
        lamps_display::DrawPadPlane(x,y,halfZoom,[&](TGraph& outline,const LAMPSPadAddress& pad) {
            outline.SetFillColor(pad.layer%2 ? c.faint : kWhite);
            outline.SetLineColor(edge);
        });
    } else {
        Axes(p,-extent,-extent,extent,extent,"X (mm)","Y (mm)",c);
        if (s.tof.available) lamps_tof::DrawBars(s.tof);
        lamps_display::DrawTPCOutline(c.line,c.other);
        for (int d:{-1,1}) {
            if (std::abs(y+d*halfZoom)<=extent)
                Line(std::max(-extent,x-halfZoom),y+d*halfZoom,std::min(extent,x+halfZoom),y+d*halfZoom,c.center,2);
            if (std::abs(x+d*halfZoom)<=extent)
                Line(x+d*halfZoom,std::max(-extent,y-halfZoom),x+d*halfZoom,std::min(extent,y+halfZoom),c.center,2);
        }
    }
    TGraph raw,pads,clusters,alerts;
    raw.SetName("rawHits"); pads.SetName("padHits");
    clusters.SetName("clusters"); alerts.SetName("repeatedLayer");
    auto add=[&](TGraph& graph,double u,double v,double z) {
        if (local && !s.Inside(u,v)) return;
        graph.SetPoint(graph.GetN(),zr?z:u,zr?std::hypot(u,v):v);
    };
    if (s.overlay&2)
        for (size_t i=0;i<s.rawX.size();++i) add(raw,s.rawX[i],s.rawY[i],s.rawZ[i]);
    if (s.overlay&1)
        for (const auto& h:s.hits) add(pads,h.x,h.y,h.z);
    for (int i=0;i<int(s.clusters.size());++i) {
        const auto& g=s.clusters[i];
        add(clusters,g.x,g.y,g.z);
        if (s.repeated[i]) add(alerts,g.x,g.y,g.z);
    }
    // A continuous background stays readable when many flagged clusters
    // project onto the same pixels. Outline individual clusters in the zoom.
    if (!local) Points(alerts,c.halo,20,1.85);
    if (s.track>=0) {
        TGraph path;
        for (const auto& point:s.tracks[s.track].points) add(path,point.x,point.y,point.z);
        Points(path,c.track,20,local?1.45:1.55);
    }
    Points(raw,c.raw,rawMark,local?.69:.39);
    Points(pads,c.pad,padMark,local?1.28:.78);
    Points(clusters,c.cluster,clusterMark,local?1.57:.89);
    if (local) Points(alerts,c.alert,alertMark,2.13);
    if (zr) {
        for (const auto& h:s.tof.hits) lamps_tof::Mark(h.detector,h.z,std::hypot(h.x,h.y));
    } else if (!local) lamps_tof::DrawHits(s.tof);
    if (focus) Dot(zr?focus->z:focus->x,zr?std::hypot(focus->x,focus->y):focus->y,c.center,24,2.55);
    p->RedrawAxis();
}
} // namespace

void DrawEvent()
{
    const Palette c;
    if (!EventCanvas()) BuildEvent(c);
    EventSummary(c);
    Projection(c,false,false);
    Projection(c,true,false);
    Projection(c,false,true);
    List(c);
    EventCanvas()->cd();
    EventCanvas()->Modified();
    EventCanvas()->Update();
}
} // namespace detail

void Sort()
{
    using detail::Inspector;
    auto& view=detail::s;
    if (view.mode==Inspector::Repeats) view.mode=view.repeats.empty()?Inspector::Gap:Inspector::Span;
    else view.mode=view.mode==Inspector::Span?Inspector::Gap:Inspector::Repeats;
    detail::s.Rank();
    Global();
}
void Browse(int direction)
{
    auto& s=detail::s;
    const int pages=(int(s.order.size())+detail::listRows-1)/detail::listRows;
    if (pages) { s.listPage=(s.listPage+direction+pages)%pages; Global(); }
}
void Overlay()
{
    auto& s=detail::s;
    if (!s.hasRaw) s.overlay=(s.overlay&1)?0:3;
    else s.overlay=s.overlay==3?1:s.overlay==1?2:s.overlay==2?0:3;
    Global();
}
} // namespace pad_view
