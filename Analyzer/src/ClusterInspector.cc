#include "../include/ClusterView.hh"
#include "../include/TPCDisplayGeometry.hh"
#include "Buttons.h"
#include "TBox.h"
#include "TButton.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TGraph.h"
#include "TH1.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMarker.h"
#include "TROOT.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace pad_view {
namespace detail {
Inspector s;

TrackPath::Point TrackPath::Midpoint() const
{
    // Select a measured position halfway along the transverse path.
    std::vector<double> distance(points.size());
    for (size_t i=1;i<points.size();++i)
        distance[i]=distance[i-1]+std::hypot(points[i].x-points[i-1].x,points[i].y-points[i-1].y);
    const double mid=distance.back()/2;
    auto k=std::lower_bound(distance.begin(),distance.end(),mid)-distance.begin();
    if (k && mid-distance[k-1]<distance[k]-mid) --k;
    return points[k];
}

void Inspector::Center()
{
    track=-1;
    zoomX=selected<0 ? 0. : clusters[selected].x;
    zoomY=selected<0 ? 0. : clusters[selected].y;
}

TCanvas* Canvas()
{
    return dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsClusters"));
}
void Text(double x,double y,const char* str,int size,int color,int align,bool bold)
{
    TLatex t;
    t.SetTextFont(bold ? 63 : 43);
    t.SetTextSize(size);
    t.SetTextAlign(align);
    t.SetTextColor(color);
    t.DrawLatex(x,y,str)->SetBit(TObject::kCannotPick);
}
void Box(double x,double y,double u,double v,int fill)
{
    auto* b=new TBox(x,y,u,v);
    b->SetFillColor(fill);
    b->SetLineColor(fill);
    b->SetBit(TObject::kCannotPick);
    b->SetBit(TObject::kCanDelete);
    b->Draw();
}
void Line(double x,double y,double u,double v,int color,int style)
{
    TLine l;
    l.SetLineColor(color);
    l.SetLineStyle(style);
    l.DrawLine(x,y,u,v)->SetBit(TObject::kCannotPick);
}
void Dot(double x,double y,int color,int style,double size)
{
    TMarker m(x,y,style);
    m.SetMarkerColor(color);
    m.SetMarkerSize(size);
    m.DrawClone()->SetBit(TObject::kCannotPick);
}
void Button(TCanvas* c,const char* title,const char* cmd,int x,int y,int width,int fill)
{
    c->cd();
    auto* b=new TButton(title,cmd,x/W,y/H,(x+width)/W,(y+34)/H);
    b->SetBit(TObject::kCanDelete);
    b->SetFillColor(fill);
    b->SetTextColor(kBlack);
    b->SetTextSize(.44);
    b->SetBorderSize(0);
    b->Draw();
}

void Build(const Colors& c)
{
    auto* cv=new TCanvas("lampsClusters","LAMPS pad hit clustering",W,H);
    cv->SetCanvasSize(W,H);
    cv->SetFillColor(kWhite);
    auto make=[&](const char* name,int x,int y,int w,int h) {
        cv->cd();
        auto* p=new TPad(name,"",x/W,y/H,(x+w)/W,(y+h)/H);
        p->SetFillColor(kWhite);
        p->SetBit(TObject::kCanDelete);
        p->Draw();
        if (x) {
            p->SetMargin(63./w,21./w,50./h,15./h);
            p->SetTicks(1,1);
            p->AddExec("padInspect","pad_view::Click();");
        }
    };
    make("summary",0,0,W,H);
    make("clustersXY",29,399,419,400);
    make("padsXY",529,399,419,400);
    make("padsZ",6,68,984,286);
    if (!cv->GetAutoExec()) cv->ToggleAutoExec();
    if (gROOT->IsBatch()) return;
    Button(cv,"< Event","pad_view::Move(-1,0)",560,867,96,c.faint);
    Button(cv,"Event >","pad_view::Move(1,0)",664,867,96,c.faint);
    Button(cv,"< Cluster","pad_view::Move(0,-1)",778,867,104,c.faint);
    Button(cv,"Cluster >","pad_view::Move(0,1)",890,867,104,c.faint);
    Button(cv,"-5 mm","pad_view::Adjust(-5)",1012,867,82,c.band);
    Button(cv,"-1 mm","pad_view::Adjust(-1)",1102,867,82,c.band);
    Button(cv,"+1 mm","pad_view::Adjust(1)",1192,867,82,c.band);
    Button(cv,"+5 mm","pad_view::Adjust(5)",1282,867,82,c.band);
    Button(cv,"Sectors","pad_view::ToggleSectors()",1378,867,90,c.faint);
    Button(cv,"Charge","pad_view::Charge()",1478,867,90,c.band);
    Button(cv,"Diffusion","pad_view::Diffusion()",459,15,108,c.band);
    Button(cv,"Global","pad_view::Global()",580,15,110,c.band);
    Button(cv,"Neighbor","pad_view::Neighbor()",705,15,130,c.pale);
    Button(cv,"Z range","pad_view::ToggleRange()",850,15,116,c.faint);
    Button(cv,"< Rows","pad_view::Page(-1)",1365,15,96,c.faint);
    Button(cv,"Rows >","pad_view::Page(1)",1470,15,96,c.faint);
}

TPad* Panel(const char* name)
{
    auto* p=static_cast<TPad*>(Canvas()->GetPrimitive(name));
    p->cd();
    p->Clear();
    return p;
}

void Axes(TPad* p,double x,double y,double u,double v,const char* tx,const char* ty,const Colors& c)
{
    auto* h=p->DrawFrame(x,y,u,v);
    h->GetXaxis()->SetTitle(tx);
    h->GetYaxis()->SetTitle(ty);
    for (TAxis* a : {h->GetXaxis(),h->GetYaxis()}) {
        a->SetTitleFont(43); a->SetLabelFont(43);
        a->SetLabelSize(14); a->SetTitleSize(16);
        a->SetTitleColor(c.ink); a->SetLabelColor(c.muted);
        a->SetAxisColor(c.muted); a->SetNdivisions(505);
        a->CenterTitle();
    }
    h->GetXaxis()->SetTitleOffset(1.24);
    h->GetYaxis()->SetTitleOffset(1.55);
}

void Overview(const Colors& c)
{
    auto* p=Panel("clustersXY");
    Axes(p,-560,-560,560,560,"X (mm)","Y (mm)",c);
    lamps_display::DrawTPCOutline(c.line,c.other);
    TGraph points;
    for (auto& g:s.clusters) points.SetPoint(points.GetN(),g.x,g.y);
    if (points.GetN()) {
        points.SetMarkerColor(c.other); points.SetMarkerStyle(20); points.SetMarkerSize(.59);
        points.DrawClone("P SAME")->SetBit(TObject::kCannotPick);
    }
    if (s.selected<0) return;
    for (int i:s.nearby) if (!s.Member(i)) Dot(s.hits[i].x,s.hits[i].y,c.near,20,.8);
    const auto& g=s.clusters[s.selected];
    Dot(g.x,g.y,c.center,24,2.4);
    Dot(g.x,g.y,c.center,33,1.7);
}

void Local(const Colors& c)
{
    auto* p=Panel("padsXY");
    if (s.selected<0) return;
    const auto& g=s.clusters[s.selected];
    double extent=26.;
    for (int i:s.nearby)
        extent=std::max(extent,5.+std::max(std::abs(s.hits[i].x-g.x),std::abs(s.hits[i].y-g.y)));
    const double x=g.x-extent,y=g.y-extent,u=g.x+extent,v=g.y+extent;
    Axes(p,x,y,u,v,"X (mm)","Y (mm)",c);
    lamps_display::DrawPadPlane(g.x,g.y,extent,[&](TGraph& outline,const LAMPSPadAddress& pad) {
        int fill=pad.layer==g.layer ? c.faint : kWhite;
        for (int i:s.nearby) {
            const auto& h=s.hits[i];
            if (pad.sector==h.sector && pad.layer==h.layer && pad.row==h.row) {
                fill=s.Member(i) ? c.band : c.pale;
                break;
            }
        }
        outline.SetFillColor(fill);
        outline.SetLineColor(pad.layer==g.layer ? c.other : c.line);
    });
    for (const auto& h:s.hits)
        if (h.x>x && h.x<u && h.y>y && h.y<v) Dot(h.x,h.y,c.other,20,.71);
    for (int i:s.nearby)
        Dot(s.hits[i].x,s.hits[i].y,s.Member(i)?c.member:c.near,s.Member(i)?20:24,s.Member(i)?1.2:1.7);
    Dot(g.x,g.y,c.center,33,2.1);
    p->RedrawAxis();
}

void ZPlot(const Colors& c)
{
    auto* p=Panel("padsZ");
    if (s.selected<0) return;
    const auto& g=s.clusters[s.selected];
    double lo=0,hi=5.;
    int left=-6,right=6;
    for (int i:s.nearby) {
        const int k=s.Offset(i);
        left=std::min(left,k); right=std::max(right,k);
        if (s.fullZ || s.Member(i)) {
            lo=std::min(lo,s.DeltaZ(i));
            hi=std::max(hi,s.DeltaZ(i));
        }
    }
    const double margin=std::max(3.,(hi-lo)*(s.fullZ?.12:.55));
    s.low=lo-margin; s.high=hi+margin;
    const double x=left-.65,u=right+.65;
    Axes(p,x,s.low,u,s.high,"Column relative to reference pad","#DeltaZ from minimum (mm)",c);
    for (int k=left;k<=right;++k) Line(k,s.low,k,s.high,c.line,3);
    Line(x,0,u,0,c.other,3);
    for (const auto& [a,b]:s.links) {
        if (s.Member(a)) Line(s.Offset(a),s.DeltaZ(a),s.Offset(b),s.DeltaZ(b),c.member);
    }
    const double mean=g.z-s.hits[s.seed].z;
    Line(x,mean,u,mean,c.center,2);
    for (int i:s.nearby) {
        const double dz=s.DeltaZ(i);
        const double inset=(s.high-s.low)*.055;
        const double plot=std::clamp(dz,s.low+inset,s.high-inset);
        Dot(s.Offset(i),plot,s.Member(i)?c.member:c.near,
            dz>plot?22:dz<plot?23:i==s.seed?21:s.Member(i)?20:24,1.42);
    }
    p->RedrawAxis();
}

void Summary(const Colors& c)
{
    auto* panel=Panel("summary");
    panel->Range(0,0,W,H);
    Box(0,850,W,H,c.navy);
    Text(27,885,"LAMPS   /   Pad clusters",25,kWhite,12,true);
    Text(345,885,Form("Event %d   (%lld/%lld)",s.event,s.entry+1,s.entries),17,c.mint);
    if (gROOT->IsBatch()) {
        Text(1562,885,"TPC    /    Same-layer pad hit analysis",19,kWhite,32);
    }
    Text(29,822,"Event XY",21,c.ink,12,true);
    Text(462,822,Form("%zu clusters",s.clusters.size()),17,c.muted,32);
    Text(526,822,"Local pads",21,c.ink,12,true);
    Text(966,822,s.prefix=="SmearedTPC"?"Smeared":s.prefix=="hit"?"Tracked input":"Unsmeared",17,c.muted,32);
    Line(999,18,999,822,c.line);
    if (s.selected<0) {
        Text(1035,808,"No pad hits in this event",22,c.ink,12,true);
        return;
    }
    const auto& g=s.clusters[s.selected];
    const auto& seed=s.hits[s.seed];
    const auto& d=s.diagnostics[s.selected];
    Text(29,367,"Z separation",21,c.ink,12,true);
    Text(229,367,Form("Min Z  %.2f mm",seed.z),17,c.muted);
    Text(462,367,Form("Link |#DeltaZ| #leq %g mm",s.policy.maxZSpan),17,c.member);
    Text(965,367,Form("Mean  %+.2f mm",g.z-seed.z),17,c.center,32);
    Text(29,33,d.neighbor<0 ? "No other cluster on the same or adjacent pads" :
         Form("Neighbor %d    Gap %.2f mm    Hits %d and %d",d.neighbor,d.gap,d.memberHit,d.otherHit),16,c.muted);
    if (gROOT->IsBatch()) Text(965,33,s.fullZ?"Full range":"Triangles mark hits outside the Z range",15,c.muted,32);

    Text(1026,815,Form("Cluster %d",s.selected),24,c.ink,12,true);
    Text(1569,815,Form("Layer %d    /    %zu hit%s",g.layer,g.hitIndices.size(),
                      g.hitIndices.size()==1?"":"s"),18,c.ink,32);
    Box(1025,697,1574,786,c.faint);
    Text(1041,763,"Z span",16,c.muted);
    Text(1041,724,Form("%.2f mm",d.span),23,c.member,12,true);
    Text(1210,763,"Energy-weighted Z",16,c.muted);
    Text(1210,724,Form("%.2f mm",g.z),23,c.center,12,true);
    Text(1428,763,"Deposit",16,c.muted);
    Text(1428,724,Form("%.2f keV",g.edep/1000.),21,c.ink,12,true);
    Text(1027,665,Form("Pair cut  %g mm",s.policy.maxZSpan),18,c.member,12,true);
    Text(1569,665,s.policy.crossSectors?"Cross-sector ON":"Cross-sector OFF",17,c.ink,32);
    Text(1027,626,"Pad hits on this layer",20,c.ink,12,true);
    Text(1569,626,Form("%zu nearby",s.nearby.size()-g.hitIndices.size()),17,c.near,32);
    Box(1025,567,1574,605,c.navy);
    Text(1036,586,"Hit",15,kWhite);
    Text(1110,586,"S / row",15,kWhite);
    Text(1297,586,"Z",15,kWhite,32);
    Text(1390,586,"#Delta min",15,kWhite,32);
    Text(1480,586,"Min gap",15,kWhite,32);
    Text(1561,586,"keV",15,kWhite,32);
    for (int j=0;j<rows;++j) {
        const int k=s.page*rows+j;
        if (k>=int(s.nearby.size())) break;
        const int i=s.nearby[k];
        const auto& hit=s.hits[i];
        const double y=549-j*29;
        const int color=s.Member(i)?c.member:c.near;
        if (i==d.memberHit || i==d.otherHit) Box(1025,y-14,1574,y+14,s.Member(i)?c.band:c.pale);
        else if (j%2==0) Box(1025,y-14,1574,y+14,c.faint);
        Text(1036,y,Form("%d",i),15,color,12,true);
        Text(1110,y,Form("%d / %+d",hit.sector,hit.row),15,color);
        Text(1297,y,Form("%.2f",hit.z),15,c.ink,32);
        Text(1390,y,Form("%+.2f",s.DeltaZ(i)),15,color,32,true);
        double gap=std::numeric_limits<double>::infinity();
        for (int m:g.hitIndices) {
            if (m==i || (!s.policy.crossSectors && hit.sector!=s.hits[m].sector)) continue;
            if (std::abs(TPCHitClustering::ColumnOffset(hit,s.hits[m]))<=1)
                gap=std::min(gap,std::abs(hit.z-s.hits[m].z));
        }
        Text(1480,y,std::isfinite(gap)?Form("%.2f",gap):"-",15,c.ink,32);
        Text(1561,y,Form("%.3f",hit.edep/1000.),15,c.ink,32);
    }
    Text(1026,253,"Z in mm.  Min gap to another member on this or an adjacent pad.",15,c.muted);
    Line(1025,233,1574,233,c.line);
    Text(1026,208,"Pair cut (mm)",16,c.ink,12,true);
    Text(1026,177,"Anchor group",15,c.member);
    Text(1026,146,"Event clusters",15,c.ink);
    int x=1177;
    for (double span : {1.,2.,3.,5.,10.,15.,20.,30.}) {
        const auto count=s.CountsAt(span);
        if (s.policy.maxZSpan==span) Box(x-25,128,x+25,225,c.band);
        Text(x,208,Form("%g",span),16,c.ink,22,true);
        Text(x,177,Form("%d",count.members),16,c.member,22,true);
        Text(x,146,Form("%d",count.clusters),15,c.ink,22);
        x+=53;
    }
    Line(1025,119,1574,119,c.line);
    Text(1026,91,"#bullet  Member",17,c.member,12,true);
    Text(1192,91,"#circ  Nearby",17,c.near,12,true);
    Text(1378,91,"#diamond  Centroid",17,c.center,12,true);
    Text(1026,32,Form("Page %d/%d    Ref %d    Anchor %d",s.page+1,
         (int(s.nearby.size())+rows-1)/rows,s.seed,s.anchor),16,c.muted);
}

void Draw(bool inspect=false,bool global=false)
{
    TVirtualPad::TContext context;
    const Colors c;
    if (global || EventCanvas() || (!inspect && !Canvas())) DrawEvent();
    DrawCharge();
    DrawDrift();
    if (!inspect && !Canvas()) return;
    if (!Canvas()) Build(c);
    Summary(c);
    Overview(c);
    Local(c);
    ZPlot(c);
    Canvas()->cd();
    Canvas()->Modified();
    Canvas()->Update();
    if (inspect && !gROOT->IsBatch()) Canvas()->RaiseWindow();
}

// Keep the relevant group visible as the user scans the event or changes cuts.
void FollowGroup()
{
    if (!s.InView() || s.rowGroup.empty()) return;
    auto it=std::find(s.order.begin(),s.order.end(),s.selected);
    if (it!=s.order.end()) s.listPage=int(it-s.order.begin())/listRows;
}

void Recompute()
{
    s.Recluster();
    s.Rank();
    FollowGroup();
    s.page=0;
    Draw();
}
} // namespace detail
using namespace detail;

void Global()
{
    TVirtualPad::TContext context;
    DrawEvent();
    if (!gROOT->IsBatch()) EventCanvas()->RaiseWindow();
}
// Moving the window is independent of inspecting a cluster. Do not raise
// the diagnostics on every click as the user follows a track across the TPC.
static void ZoomAt(double x,double y,int track)
{
    s.zoomX=x;
    s.zoomY=y;
    s.track=track;
    int id=-1;
    double best=std::numeric_limits<double>::infinity();
    for (int i=0;i<int(s.clusters.size());++i) {
        const auto& g=s.clusters[i];
        if (!s.Inside(g.x,g.y)) continue;
        const double distance=std::hypot(g.x-x,g.y-y);
        if (distance<best) { best=distance; id=i; }
    }
    if (id>=0 && id!=s.selected) { s.Select(id); s.page=0; }
    FollowGroup();
    Draw();
}
void MoveTrack(int direction)
{
    const int n=s.tracks.size();
    if (!n) return;
    const int current=s.track<0 && direction<0 ? 0 : s.track;
    const int next=(current+direction+n)%n;
    const auto point=s.tracks[next].Midpoint();
    ZoomAt(point.x,point.y,next);
}
void Inspect() { if (s.InView()) Draw(true); }
void Select(int id)
{
    if (id<0 || id>=int(s.clusters.size())) return;
    s.Select(id);
    s.Center();
    s.page=0;
    Inspect();
}
void Neighbor()
{
    if (s.selected>=0) Select(s.diagnostics[s.selected].neighbor);
}
void SetSpan(double mm)
{
    if (!std::isfinite(mm) || mm<0.) return;
    s.policy.maxZSpan=mm;
    Recompute();
}
void Adjust(double delta) { SetSpan(std::max(0.,s.policy.maxZSpan+delta)); }
void ToggleSectors() { s.policy.crossSectors=!s.policy.crossSectors; Recompute(); }
void ToggleRange() { s.fullZ=!s.fullZ; Draw(); }
void Page(int direction)
{
    const int n=(int(s.nearby.size())+rows-1)/rows;
    if (n) { s.page=(s.page+direction+n)%n; Draw(); }
}
void Move(int events,int clusters)
{
    if (events && s.entries) {
        s.Read((s.entry+events+s.entries)%s.entries);
        Draw();
    } else if (!s.clusters.empty()) {
        const int n=s.clusters.size();
        Select((s.selected+clusters+n)%n);
    }
}

// Find the closest mark in screen pixels so unequal axis scales do not bias selection.
void Pick(const char* name,double x,double y)
{
    const std::string plot(name);
    auto* cv=plot.rfind("event",0)==0 ? EventCanvas() : Canvas();
    auto* p=cv ? dynamic_cast<TPad*>(cv->GetPrimitive(name)) : nullptr;
    if (!p) return;
    if (plot=="eventXY") {
        int track=s.track;
        if (track>=0) {
            const auto& path=s.tracks[track].points;
            if (std::none_of(path.begin(),path.end(),[&](const auto& point) {
                return std::abs(point.x-x)<=halfZoom && std::abs(point.y-y)<=halfZoom;
            })) track=-1;
        }
        ZoomAt(x,y,track);
        return;
    }
    if (s.selected<0) return;
    double best=14.;
    int id=-1,hit=-1;
    auto test=[&](double u,double v,int candidate,int sample) {
        const double distance=std::hypot(p->XtoAbsPixel(x)-p->XtoAbsPixel(u),
                                         p->YtoAbsPixel(y)-p->YtoAbsPixel(v));
        if (distance<best) { best=distance; id=candidate; hit=sample; }
    };
    if (plot=="eventList") {
        const int row=int((p->GetUymax()-y))+s.listPage*listRows;
        if (row>=0 && row<int(s.order.size())) Select(s.order[row]);
        return;
    }
    if (plot=="padsZ") {
        const double edge=.055*(s.high-s.low);
        for (int i:s.nearby)
            test(s.Offset(i),std::clamp(s.DeltaZ(i),s.low+edge,s.high-edge),s.owner[i],i);
    } else if (plot=="padsXY") {
        for (int i=0;i<int(s.hits.size());++i)
            test(s.hits[i].x,s.hits[i].y,s.owner[i],i);
    } else if (plot=="clustersXY" || plot=="eventZR" || plot=="eventZoom") {
        for (int i=0;i<int(s.clusters.size());++i) {
            const auto& g=s.clusters[i];
            const double u=plot=="eventZR" ? g.z : g.x;
            const double v=plot=="eventZR" ? std::hypot(g.x,g.y) : g.y;
            if (u>=p->GetUxmin() && u<=p->GetUxmax() && v>=p->GetUymin() && v<=p->GetUymax())
                test(u,v,i,-1);
        }
    }
    if (id<0) return;
    s.Select(id);
    if (hit>=0) s.anchor=hit;
    if (plot=="eventZR" || !s.InView()) s.Center();
    FollowGroup();
    s.page=0;
    Inspect();
}

void Click()
{
    if (!gPad || gPad->GetEvent()!=kButton1Up) return;
    const double x=gPad->AbsPixeltoX(gPad->GetEventX());
    const double y=gPad->AbsPixeltoY(gPad->GetEventY());
    if (x<gPad->GetUxmin() || x>gPad->GetUxmax() || y<gPad->GetUymin() || y>gPad->GetUymax()) return;
    Pick(gPad->GetName(),x,y);
}

TCanvas* Open(const std::string& file,Long64_t entry,int cluster,double maxZSpan,
              bool crossSectors,const std::string& source)
{
    Inspector next;
    next.file=file;
    next.prefix=source;
    next.policy.maxZSpan=maxZSpan;
    next.policy.crossSectors=crossSectors;
    next.Read(entry,cluster);
    s=std::move(next);
    Draw(cluster>=0,cluster<0);
    if (cluster<0 && !gROOT->IsBatch()) EventCanvas()->RaiseWindow();
    return cluster<0 ? EventCanvas() : Canvas();
}
} // namespace pad_view
