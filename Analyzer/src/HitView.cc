#include "../../include/LAMPSPadGeometry.hh"
#include "../include/TPCHitClustering.hh"
#include "../include/TPCDisplayGeometry.hh"
#include "../include/LAMPSTOFDisplay.hh"
#include "TButton.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMath.h"
#include "TPad.h"
#include "TROOT.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <map>
#include <tuple>
#include <utility>
#include <string>
#include <vector>

namespace lamps_display {
using D = std::vector<double>;
using I = std::vector<int>;
std::string filename;
TPCHitClustering clustering;
Long64_t current = 0, entries = 0;

using Clusters = std::vector<TPCHitCluster>;

// In electron mode raw coordinates are cloud centroids. A pad can receive
// electrons from several centroids, and a centroid can feed several pads.
struct ElectronData {
    TTreeReader& reader;
    explicit ElectronData(TTreeReader& r) : reader(r) {}
    TTreeReaderValue<double> w{reader,"TPCWValue"};
    TTreeReaderValue<I> source{reader,"SmearedTPCrawSourceIndex"};
    TTreeReaderValue<I> generated{reader,"SmearedTPCrawNElectrons"};
    TTreeReaderValue<I> collected{reader,"SmearedTPCnElectrons"};
    TTreeReaderValue<I> index{reader,"SmearedTPCcontributorIndex"};
    TTreeReaderValue<I> count{reader,"SmearedTPCcontributorNElectrons"};
    TTreeReaderValue<D> z{reader,"SmearedTPCcontributorZ"};
};

struct Hits {
    std::unique_ptr<ElectronData> electrons;
    TTreeReader& reader;
    std::string prefix;
    Hits(TTreeReader& r, std::string p="") : reader(r), prefix(std::move(p)) {}
    TTreeReaderValue<D> rx{reader,(prefix+"TPCrawX").c_str()}, ry{reader,(prefix+"TPCrawY").c_str()}, rz{reader,(prefix+"TPCrawZ").c_str()};
    TTreeReaderValue<D> re{reader,(prefix+"TPCrawEdep").c_str()}, x{reader,(prefix+"TPCx").c_str()}, y{reader,(prefix+"TPCy").c_str()}, z{reader,(prefix+"TPCz").c_str()};
    TTreeReaderValue<D> energy{reader,(prefix+"TPCedep").c_str()};
    TTreeReaderValue<I> rawTrack{reader,(prefix+"TPCrawTrackID").c_str()};
    TTreeReaderValue<I> rs{reader,(prefix+"TPCrawSector").c_str()}, rl{reader,(prefix+"TPCrawLayer").c_str()}, rr{reader,(prefix+"TPCrawRow").c_str()};
    TTreeReaderValue<I> sector{reader,(prefix+"TPCsector").c_str()}, layer{reader,(prefix+"TPClayer").c_str()}, row{reader,(prefix+"TPCrow").c_str()};
    TTreeReaderValue<I> n{reader,(prefix+"TPCnRaw").c_str()};
    Clusters reconstruct() {
        std::vector<TPCHit> hits;
        hits.reserve(x->size());
        for (size_t i=0;i<x->size();++i)
            hits.push_back({sector->at(i),layer->at(i),row->at(i),
                            x->at(i),y->at(i),z->at(i),energy->at(i)});
        return clustering.Run(hits);
    }
    bool valid() {
        const auto a = rx->size(), b = x->size();
        if (energy->size()!=b || layer->size()!=b || sector->size()!=b || row->size()!=b ||
            y->size()!=b || z->size()!=b || n->size()!=b) return false;
        for (size_t i=0;i<b;++i) {
            const int l=layer->at(i);
            if (!lamps_pad::validAddress(sector->at(i),l,row->at(i)) ||
                !std::isfinite(energy->at(i)) || energy->at(i)<=0 ||
                !std::isfinite(x->at(i)) || !std::isfinite(y->at(i)) ||
                !std::isfinite(z->at(i))) return false;
        }
        return rawTrack->size()==a && ry->size()==a && rz->size()==a && re->size()==a &&
               rs->size()==a && rl->size()==a && rr->size()==a;
    }
};

struct Event {
    TTreeReader reader;
    TTreeReaderValue<int> id{reader,"eventID"};
    TTreeReaderValue<Long64_t> seed{reader,"genSeed"};
    TTreeReaderValue<std::string> mode{reader,"genMode"};
    TTreeReaderValue<I> pdg{reader,"genPDG"}, track{reader,"genTrackID"};
    TTreeReaderValue<D> px{reader,"genPx"}, py{reader,"genPy"}, pz{reader,"genPz"};
    Hits original{reader};
    lamps_tof::Event tof;
    std::unique_ptr<Hits> smeared;
    std::unique_ptr<TTreeReaderValue<double>> readout, diffusionT, diffusionL;
    explicit Event(TTree* tree) : reader(tree) {
        if (tree->GetBranch("TPCReadoutZ") && tree->GetBranch("TPCDiffusionT") && tree->GetBranch("TPCDiffusionL")) {
            readout=std::make_unique<TTreeReaderValue<double>>(reader,"TPCReadoutZ");
            diffusionT=std::make_unique<TTreeReaderValue<double>>(reader,"TPCDiffusionT");
            diffusionL=std::make_unique<TTreeReaderValue<double>>(reader,"TPCDiffusionL");
        }
        if (tree->GetBranch("SmearedTPCrawX")) {
            smeared=std::make_unique<Hits>(reader,"Smeared");
            if (tree->GetBranch("SmearedTPCrawSourceIndex"))
                smeared->electrons=std::make_unique<ElectronData>(reader);
        }
    }
    bool valid() {
        const auto c=pdg->size();
        if (!original.valid() || track->size()!=c || px->size()!=c ||
            py->size()!=c || pz->size()!=c) return false;
        if (!smeared) return true;
        if (!smeared->valid()) return false;
        if (!smeared->electrons)
            return *smeared->rawTrack==*original.rawTrack && *smeared->re==*original.re;

        auto& cloud=*smeared->electrons;
        if (cloud.source->size()!=smeared->rx->size() ||
            cloud.generated->size()!=cloud.source->size() ||
            cloud.collected->size()!=smeared->x->size() ||
            cloud.index->size()!=cloud.count->size() ||
            cloud.index->size()!=cloud.z->size() || !(*cloud.w>0.)) return false;
        for (size_t i=0;i<cloud.source->size();++i) {
            const size_t j=cloud.source->at(i);
            if (j>=original.rx->size() || cloud.generated->at(i)<=0 ||
                smeared->rawTrack->at(i)!=original.rawTrack->at(j) ||
                smeared->re->at(i)!=original.re->at(j)) return false;
        }
        return true;
    }
};

constexpr double halfWidth = 50.; // mm
I trackChoices;
int currentTrack = 0;

struct TrackView {
    int id = 0;
    D rx, ry, x, y;
    D sharedX, sharedY;
    std::vector<bool> onTrack;
    double cx = 0., cy = 0.;
    size_t detailIndex = 0;
    struct Deposit { double z, energy; };
    std::vector<Deposit> deposits;
    I choices;

    bool inside(double a, double b) const {
        return std::abs(a-cx) <= halfWidth && std::abs(b-cy) <= halfWidth;
    }

    bool select(Hits& e, const I& tracks, int requested, const TrackView* reference=nullptr) {
        onTrack.assign(e.x->size(),false);
        std::map<int, size_t> counts;
        for (int t : *e.rawTrack) ++counts[t];
        for (int t : tracks)
            if (counts.count(t)) choices.push_back(t);
        // Normally cycle through primaries with hits. Direct selection also accepts secondaries.
        if (choices.empty())
            for (const auto& item : counts) choices.push_back(item.first);
        if (requested) {
            if (reference && e.electrons && !counts.count(requested)) {
                // A track made entirely of zero-yield steps has no centroid.
                id=requested;
                cx=reference->cx;
                cy=reference->cy;
                return true;
            }
            if (!counts.count(requested)) {
                std::cerr << "Track " << requested << " has no raw TPC hits. Available tracks:";
                for (int t : choices) std::cerr << " " << t;
                std::cerr << '\n';
                return false;
            }
            id = requested;
        } else if (!choices.empty()) {
            id = *std::max_element(choices.begin(), choices.end(),
                [&](int a,int b){return counts.at(a) < counts.at(b);});
        } else return true;

        // Each raw vector retains Geant4 step order within a track.
        D distance;
        using Pad = std::tuple<int,int,int>;
        std::map<Pad, std::vector<size_t>> byPad;
        for (size_t i=0; i<e.rx->size(); ++i) {
            if (e.rawTrack->at(i)==id) {
                const double a=e.rx->at(i), b=e.ry->at(i);
                distance.push_back(rx.empty() ? 0. : distance.back()+std::hypot(a-rx.back(),b-ry.back()));
                rx.push_back(a);
                ry.push_back(b);
            }
            if (!e.electrons && e.rs->at(i)>0 && e.re->at(i)>0 && std::isfinite(e.re->at(i)) && std::isfinite(e.rz->at(i)))
                byPad[{e.rs->at(i),e.rl->at(i),e.rr->at(i)}].push_back(i);
        }
        // Snap the half-length point to a recorded hit, even if the track crosses a gap.
        const double mid=distance.back()/2.;
        auto k=std::lower_bound(distance.begin(),distance.end(),mid)-distance.begin();
        if (k && mid-distance[k-1] < distance[k]-mid) --k;
        // Hold the window fixed when diffusion changes the apparent path length.
        cx=reference ? reference->cx : rx[k];
        cy=reference ? reference->cy : ry[k];

        // LAMPSTPCHit::Cluster writes each pad's groups in increasing Z order.
        // Consume their stored sizes before filtering, including other tracks on the same pad.
        for (auto& item : byPad)
            std::sort(item.second.begin(),item.second.end(),
                      [&](size_t a,size_t b){return e.rz->at(a)>e.rz->at(b);});
        size_t cursor=0;
        for (size_t i=0;i<e.x->size();++i) {
            const int n=e.n->at(i);
            if (n<=0) return false;
            std::vector<Deposit> selected;
            double energy=0., wz=0.;
            auto add=[&](size_t h,double z,double weight) {
                energy+=weight;
                wz+=weight*z;
                if (e.rawTrack->at(h)==id) selected.push_back({z,weight});
            };
            if (e.electrons) {
                // The pad that contains the centroid need not have collected
                // any of the electrons. Use the actual per-pad contributions.
                auto& cloud=*e.electrons;
                if (cursor+n>cloud.index->size()) return false;
                int total=0;
                for (int j=0;j<n;++j,++cursor) {
                    const size_t h=cloud.index->at(cursor);
                    const int count=cloud.count->at(cursor);
                    if (h>=e.rx->size() || count<=0 || count>cloud.generated->at(h)) return false;
                    total+=count;
                    add(h,cloud.z->at(cursor),count*(*cloud.w));
                }
                if (total!=cloud.collected->at(i)) return false;
            } else {
                auto& indices=byPad[{e.sector->at(i),e.layer->at(i),e.row->at(i)}];
                if (static_cast<size_t>(n)>indices.size()) return false;
                for (int j=0;j<n;++j) {
                    const size_t h=indices.back();
                    indices.pop_back();
                    add(h,e.rz->at(h),e.re->at(h));
                }
            }
            if (std::abs(wz/energy-e.z->at(i))>1.e-6 ||
                std::abs(energy-e.energy->at(i))>1.e-7*energy) return false;
            if (selected.empty()) continue;
            onTrack[i]=true;
            x.push_back(e.x->at(i));
            y.push_back(e.y->at(i));
            if (selected.size()!=static_cast<size_t>(n)) {
                sharedX.push_back(x.back());
                sharedY.push_back(y.back());
            }
            const bool inZoom=inside(x.back(),y.back());
            const bool previousInZoom=!deposits.empty() && inside(e.x->at(detailIndex),e.y->at(detailIndex));
            if (deposits.empty() || (inZoom && !previousInZoom) ||
                (inZoom==previousInZoom && selected.size()>deposits.size())) {
                detailIndex=i;
                deposits=std::move(selected);
            }
        }
        for (const auto& item : byPad) if (!item.second.empty()) return false;
        return !e.electrons || cursor==e.electrons->index->size();
    }
};

struct Colors {
    int ink = TColor::GetColor("#132D46"), muted = TColor::GetColor("#536C81");
    int raw = TColor::GetColor("#007C97"), padHit = TColor::GetColor("#DB571B");
    int cluster = TColor::GetColor("#B11C68");
    int grid = TColor::GetColor("#DCE5EC"), rim = TColor::GetColor("#91A7BB");
    int focus = TColor::GetColor("#7755B8");
    int pale = TColor::GetColor("#EFF5F8");
};

void label(double x, double y, const char* text, int size, int color, int align=12, bool bold=false) {
    TLatex t;
    t.SetTextFont(bold ? 63 : 43);
    t.SetTextSize(size);
    t.SetTextColor(color);
    t.SetTextAlign(align);
    t.DrawLatex(x,y,text);
}

void line(double x1,double y1,double x2,double y2,int color,int width=1,int style=1) {
    TLine l;
    l.SetLineWidth(width);
    l.SetLineStyle(style);
    l.SetLineColor(color);
    l.DrawLine(x1,y1,x2,y2);
}

void points(const D& x,const D& y,int color,int style,double size) {
    if (x.empty()) return;
    auto* g = new TGraph(x.size(), x.data(), y.data());
    g->SetBit(TObject::kCanDelete);
    g->SetMarkerColor(color);
    g->SetMarkerStyle(style);
    g->SetMarkerSize(size);
    g->Draw("P SAME");
}

void chart(TPad* body, const char* name, double x,double y,double w,double h,
           double xmin,double ymin,double xmax,double ymax,const Colors& c,
           const char* xtitle,const char* ytitle) {
    body->cd();
    const double bottom=body->GetY1(), height=body->GetY2()-bottom;
    auto* p = new TPad(name,"",x/1600.,(y-bottom)/height,(x+w)/1600.,(y+h-bottom)/height);
    p->SetBit(TObject::kCanDelete);
    p->SetFillColor(kWhite);
    p->SetMargin(57/w,18/w,50/h,11/h);
    p->SetFrameLineColor(c.rim);
    p->Draw();
    p->cd();
    auto* frame = p->DrawFrame(xmin,ymin,xmax,ymax);
    frame->GetXaxis()->SetTitle(xtitle);
    frame->GetYaxis()->SetTitle(ytitle);
    for (auto* axis : {frame->GetXaxis(),frame->GetYaxis()}) {
        axis->SetNdivisions(505);
        axis->SetLabelFont(43);
        axis->SetLabelSize(14);
        axis->SetTitleFont(43);
        axis->SetTitleSize(16);
        axis->SetLabelColor(c.muted);
        axis->SetAxisColor(c.rim);
        axis->SetTitleColor(c.ink);
        axis->SetTickLength(.012);
    }
    frame->GetYaxis()->SetTitleOffset(1.45);
    frame->GetXaxis()->SetTitleOffset(1.45);
}

void plane(TPad* body, const lamps_tof::Event& tof, const TrackView& t, const Colors& c, double left,
           const char* name, const char* title, const D& x, const D& y,
           int color, int marker, double size) {
    body->cd();
    label(left+38,748,title,22,color,12,true);
    label(left+368,748,Form("%zu",x.size()),19,c.muted,32);
    const auto r=lamps_tof::extent;
    chart(body,name,left,336,394,380,-r,-r,r,r,c,"X (mm)","Y (mm)");
    lamps_tof::DrawBars(tof);
    DrawTPCOutline(c.grid,c.rim);
    points(x,y,color,marker,size);
    lamps_tof::DrawHits(tof);
    if (!t.rx.empty()) {
        const double a=t.cx-halfWidth, b=t.cx+halfWidth;
        const double u=t.cy-halfWidth, v=t.cy+halfWidth;
        line(a,u,b,u,c.focus,2);
        line(b,u,b,v,c.focus,2);
        line(b,v,a,v,c.focus,2);
        line(a,v,a,u,c.focus,2);
    }
    body->cd();
}

// Reuse the same signed rows, sector rotations and clipped cells as the hit lookup.
void padPlane(Hits& e, const TrackView& t, const Colors& c) {
    const int alternate = TColor::GetColor("#F7FAFC");
    const int edge = TColor::GetColor("#B4C5D4");
    const int highlight = TColor::GetColor("#DCD2FA");
    DrawPadPlane(t.cx,t.cy,halfWidth,[&](TGraph& outline,const LAMPSPadAddress& pad) {
        const auto k=t.detailIndex;
        const bool selected=!t.deposits.empty() && pad.sector==e.sector->at(k) &&
            pad.layer==e.layer->at(k) && pad.row==e.row->at(k);
        outline.SetFillColor(selected ? highlight : (pad.layer%2 ? c.pale : alternate));
        outline.SetLineColor(edge);
    });
}

void zoom(TPad* body, const lamps_tof::Event& tof, Hits& e, const TrackView& t, const Clusters& clusters, const Colors& c) {
    label(1238,748,Form("Track %d zoom",t.id),22,c.focus,12,true);
    label(1570,748,"100 #times 100 mm",18,c.muted,32);
    if (t.rx.empty()) {
        label(1238,666,e.electrons ? "No electrons on this track" : "No TPC hits in this event",18,c.muted);
        return;
    }
    const double a=t.cx-halfWidth, b=t.cx+halfWidth;
    const double u=t.cy-halfWidth, v=t.cy+halfWidth;
    chart(body,"zoomXY",1200,336,394,380,a,u,b,v,c,"X (mm)","Y (mm)");
    padPlane(e,t,c);
    lamps_tof::DrawBars(tof,t.cx,t.cy,halfWidth);
    gPad->RedrawAxis();
    auto draw=[&](const D& x,const D& y,int color,int style,double size) {
        D xx,yy;
        for (size_t i=0;i<x.size();++i) if (t.inside(x[i],y[i])) {
            xx.push_back(x[i]);
            yy.push_back(y[i]);
        }
        points(xx,yy,color,style,size);
    };
    // Filter only for display. A shared cluster keeps its full event centroid.
    D sx,sy;
    for (const auto& group : clusters) {
        if (std::any_of(group.hitIndices.begin(),group.hitIndices.end(),
                        [&](size_t i){return t.onTrack[i];})) {
            sx.push_back(group.x);
            sy.push_back(group.y);
        }
    }
    draw(t.rx,t.ry,c.raw,20,.92);
    draw(t.x,t.y,c.padHit,24,1.8);
    draw(t.sharedX,t.sharedY,c.ink,25,2.35);
    draw(sx,sy,c.cluster,33,1.28);
    lamps_tof::DrawHits(tof,t.cx,t.cy,halfWidth,t.id);
    body->cd();
}

void longitudinal(TPad* body,const lamps_tof::Event& tof,Hits& e,const Clusters& clusters,const Colors& c) {
    label(47,305,"Longitudinal projection",21,c.ink,12,true);
    label(341,305,"#bullet  Raw",17,c.raw,12,true);
    label(435,305,"#circ  Pad hit",17,c.padHit,12,true);
    label(560,305,"#diamond  Cluster",17,c.cluster,12,true);
    const int range=tof.available ? 800 : 620, upper=tof.available ? 760 : 600;
    chart(body,"longitudinal",7,-104,730,381,-range,0,range,upper,c,"Z (mm)","Radius (mm)");
    for (int r=100;r<upper;r+=100) line(-range,r,range,r,c.grid);
    for (int z=-600;z<=600;z+=200) line(z,0,z,upper,c.grid);
    D rawR,padHitR;
    for (size_t i=0;i<e.rx->size();++i) rawR.push_back(std::hypot(e.rx->at(i),e.ry->at(i)));
    for (size_t i=0;i<e.x->size();++i) padHitR.push_back(std::hypot(e.x->at(i),e.y->at(i)));
    D clusterR,clusterZ;
    for (const auto& g : clusters) {
        clusterR.push_back(std::hypot(g.x,g.y));
        clusterZ.push_back(g.z);
    }
    points(*e.rz,rawR,c.raw,20,.57);
    points(*e.z,padHitR,c.padHit,24,1.35);
    points(clusterZ,clusterR,c.cluster,33,.81);
    for (const auto& h : tof.hits)
        lamps_tof::Mark(h.detector,h.z,std::hypot(h.x,h.y));
    body->cd();
}

void trackInfo(Event& e,const TrackView& t,const Colors& c) {
    label(774,305,"Selected track",21,c.ink,12,true);
    if (t.rx.empty()) return;
    label(1106,305,Form("ID %d",t.id),20,c.focus,32,true);
    const auto it=std::find(e.track->begin(),e.track->end(),t.id);
    if (it!=e.track->end()) {
        const size_t i=it-e.track->begin();
        const double px=e.px->at(i),py=e.py->at(i),pz=e.pz->at(i);
        const double pt=std::hypot(px,py);
        const int pdg=e.pdg->at(i);
        const char* particle = pdg==211 ? "#pi^{+}" : pdg==-211 ? "#pi^{-}" :
                               pdg==2212 ? "proton" : Form("PDG %d",pdg);
        label(774,260,particle,21,c.ink,12,true);
        label(1106,260,Form("p = %.3f GeV/c",std::hypot(pt,pz)),18,c.ink,32);
        label(774,226,Form("#theta = %.1f#circ",std::atan2(pt,pz)*TMath::RadToDeg()),17,c.ink);
        label(1106,226,Form("#phi = %.1f#circ",std::atan2(py,px)*TMath::RadToDeg()),17,c.ink,32);
    } else label(774,260,"Non-primary track",18,c.ink);
    label(774,187,e.mode->c_str(),16,c.muted);
    label(1106,187,Form("Seed  %lld",*e.seed),16,c.muted,32);
    line(774,163,1106,163,c.grid);
    label(774,136,Form("Zoom center  (%.1f, %.1f) mm",t.cx,t.cy),16,c.focus,12,true);
    label(774,101,Form("Pair |#DeltaZ| #leq %g mm",clustering.maxZSpan),16,c.cluster);
    label(774,64,Form("Shared pad hits   %zu",t.sharedX.size()),16,c.muted);
    if (!t.sharedX.empty()) label(774,34,"Squares mark shared pad hits in zoom",15,c.muted);
    if (e.tof.available) {
        const lamps_tof::Hit* first=nullptr;
        int count=0;
        for (const auto& h : e.tof.hits) if (h.track==t.id) {
            ++count;
            if (!first || h.time<first->time) first=&h;
        }
        if (first) {
            label(774,-91,Form("%sTOF %d    %.3f ns    %.3f MeV%s",first->detector?"F":"B",
                  first->segment,first->time,first->edep/1.e6,count>1 ? "   (first)" : ""),
                  15,lamps_tof::Color(first->detector),12,true);
        } else label(774,-91,"No TOF hit for this track",15,c.muted);
    }
    if (e.readout) {
        line(774,9,1106,9,c.grid);
        label(774,-20,Form("Readout Z   %g mm",**e.readout),16,c.ink);
        label(774,-58,Form("D_{T}   %g     D_{L}   %g   #mum/#sqrt{cm}",
                            (**e.diffusionT)*1000.,(**e.diffusionL)*1000.),16,c.ink);
    }
}

void detail(TPad* body,Hits& e,const TrackView& t,const Colors& c) {
    label(1178,305,"Pad detail",21,c.focus,12,true);
    if (t.deposits.empty()) {
        label(1178,254,"No pad hits on this track",17,c.muted);
        return;
    }
    const size_t k=t.detailIndex;
    label(1568,305,Form("S%d   L%d   R%+d",e.sector->at(k),e.layer->at(k),e.row->at(k)),17,c.muted,32);
    D z,energy;
    for (const auto& deposit : t.deposits) {
        z.push_back(deposit.z);
        energy.push_back(deposit.energy/1000.);
    }
    const double mean=e.z->at(k);
    const bool shared=t.deposits.size()!=static_cast<size_t>(e.n->at(k));
    if (e.electrons)
        label(1178,268,Form("%d electrons in pad hit",e.electrons->collected->at(k)),16,c.raw);
    else
        label(1178,268,Form("%zu raw deposit%s",z.size(),z.size()==1?"":"s"),16,c.raw);
    label(1568,268,Form("%s#LTZ#GT = %.3f mm",shared?"Shared ":"",mean),16,c.padHit,32);
    const auto limits=std::minmax_element(z.begin(),z.end());
    const double lo=std::min(mean,*limits.first),hi=std::max(mean,*limits.second);
    const double margin=std::max(.1,.12*(hi-lo));
    const double top=1.18 * *std::max_element(energy.begin(),energy.end());
    chart(body,"detail",1158,-104,430,346,lo-margin,0,hi+margin,top,c,"Z (mm)","Energy (keV)");
    for (size_t i=0;i<z.size();++i) line(z[i],0,z[i],energy[i],c.raw,2);
    points(z,energy,c.raw,20,.75);
    line(mean,0,mean,top,c.padHit,2,2);
    body->cd();
}

void projections(TPad* body,const lamps_tof::Event& tof,Hits& e,const TrackView& t,const Clusters& clusters,
                 const Colors& c,const char* name) {
    D sx,sy;
    for (const auto& group : clusters) {
        sx.push_back(group.x);
        sy.push_back(group.y);
    }
    plane(body,tof,t,c,2,"rawXY",e.electrons ? "Smeared raw centroids" : Form("%s raw hits",name),*e.rx,*e.ry,c.raw,20,.49);
    plane(body,tof,t,c,401,"padHitXY",Form("%s pad hits",name),*e.x,*e.y,c.padHit,20,.59);
    plane(body,tof,t,c,800,"clusterXY",Form("%s clusters",name),sx,sy,c.cluster,33,.89);
    zoom(body,tof,e,t,clusters,c);
}

// 0 compares both paths, 1 and 2 show the full detail panels for one path.
int viewMode=0;

TCanvas* ResidualCanvas()
{
    return dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsTPCResiduals"));
}

// Compare actual raw coordinates, before pad quantization. Electron clouds
// may skip source steps, so matching by ordinal is valid only in single mode.
void DrawResiduals(Event& event,int track)
{
    if (!event.smeared) return;
    TVirtualPad::TContext context;
    auto* cv=ResidualCanvas();
    if (cv) cv->Clear();
    else cv=new TCanvas("lampsTPCResiduals","TPC hit position residuals",1380,470);
    cv->SetCanvasSize(1380,470);
    cv->SetFillColor(kWhite);
    cv->cd();
    TLatex title;
    title.SetTextFont(132); title.SetTextAlign(22); title.SetTextSize(.053);
    auto& smeared=*event.smeared;
    title.DrawLatexNDC(.5,.945,Form("Event %d    /    %s minus original raw hit    /    All hits (black), track %d (blue)",
                                   *event.id,smeared.electrons ? "Electron centroid" : "Smeared hit",track));
    auto* body=new TPad("residualPanels","",0.,0.,1.,.89);
    body->SetBit(TObject::kCanDelete);
    body->Draw();
    body->Divide(3,1,.001,.001);
    auto panel=[&](int n,const char* axis,const D& original,const D& shifted) {
        body->cd(n);
        gPad->SetTicks(1,1);
        gPad->SetMargin(.15,.05,.155,.06);
        D delta;
        I ids;
        double extent=.001;
        for (size_t i=0;i<shifted.size();++i) {
            const auto j=smeared.electrons ? smeared.electrons->source->at(i) : i;
            delta.push_back(shifted[i]-original.at(j));
            ids.push_back(event.original.rawTrack->at(j));
            extent=std::max(extent,std::abs(delta.back()));
        }
        extent*=1.04;
        TH1D all(Form("rawDelta%s",axis),"",81,-extent,extent);
        all.SetDirectory(nullptr);
        all.SetStats(false);
        all.SetLineColor(kBlack);
        all.SetLineWidth(2);
        all.GetXaxis()->SetTitle(Form("#Delta#it{%s} (mm)",axis));
        all.GetYaxis()->SetTitle("Hits");
        for (auto* ax:{all.GetXaxis(),all.GetYaxis()}) {
            ax->SetTitleFont(132); ax->SetLabelFont(132);
            ax->SetTitleSize(.06); ax->SetLabelSize(.05); ax->SetTitleOffset(1.12);
            ax->SetNdivisions(505);
        }
        TH1D selected(all);
        selected.SetName(Form("trackDelta%s",axis));
        selected.SetLineColor(kBlue+1);
        for (size_t i=0;i<delta.size();++i) {
            all.Fill(delta[i]);
            if (ids[i]==track) selected.Fill(delta[i]);
        }
        all.SetMaximum(std::max(1.,all.GetMaximum()*1.22));
        all.DrawCopy("HIST");
        selected.DrawCopy("HIST SAME");
        title.SetTextSize(.047);
        title.DrawLatexNDC(.55,.885,Form("Mean %.3g mm     RMS %.3g mm",all.GetMean(),all.GetRMS()));
    };
    panel(1,"x",*event.original.rx,*smeared.rx);
    panel(2,"y",*event.original.ry,*smeared.ry);
    panel(3,"z",*event.original.rz,*smeared.rz);
    cv->Modified();
    cv->Update();
}

TCanvas* Show(Long64_t entry, int trackID=0) {
    std::unique_ptr<TFile> file(TFile::Open(filename.c_str(),"READ"));
    if (!file || file->IsZombie()) return nullptr;
    auto* tree = file->Get<TTree>("tree");
    if (!tree || !tree->GetBranch("TPCrawX") || !tree->GetBranch("TPCrawTrackID") || !tree->GetBranch("TPCx") || !tree->GetBranch("TPCedep") || !tree->GetBranch("genPDG")) {
        std::cerr << "Expected a LAMPSMC tree with generator, raw TPC and pad hit branches. Regenerate older files.\n";
        return nullptr;
    }
    entries=tree->GetEntries();
    if (entry<0 || entry>=entries) {
        std::cerr<<"Entry "<<entry<<" outside tree with "<<entries<<" entries.\n";
        return nullptr;
    }
    Event e(tree);
    auto tof=lamps_tof::Reader::Bind(*tree,e.reader);
    if (e.reader.SetEntry(entry)!=TTreeReader::kEntryValid || !e.valid()) {
        std::cerr << "Cannot read consistent generator and hit vectors at entry " << entry << '\n';
        return nullptr;
    }
    if (tof) e.tof=tof->Read();
    const bool compare=e.smeared && viewMode==0;
    const bool showSmeared=e.smeared && viewMode==2;
    TrackView t,st;
    if (!t.select(e.original,*e.track,trackID) ||
        (e.smeared && !st.select(*e.smeared,*e.track,t.id,&t))) {
        if (!trackID || std::find(e.original.rawTrack->begin(),e.original.rawTrack->end(),trackID)!=e.original.rawTrack->end())
            std::cerr << "Cannot match raw hits to the saved pad hits.\n";
        return nullptr;
    }
    currentTrack=t.id;
    trackChoices=t.choices;
    current=entry;
    Colors c;
    auto* canvas=dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsTPCDisplay"));
    if (!canvas) {
        canvas=new TCanvas("lampsTPCDisplay","LAMPS TPC hit smearing",1600,974);
        if (gROOT->IsBatch()) canvas->SetCanvasSize(1600,974);
        canvas->SetFillColor(c.ink);
        canvas->Range(0,0,1600,974);
        label(24,934,gROOT->IsBatch() ? "LAMPS   /   TPC hit smearing" : "LAMPS TPC",23,kWhite,12,true);
        if (gROOT->IsBatch()) {
            label(1124,934,"#bullet  Raw",18,TColor::GetColor("#65D9EC"),12,true);
            label(1250,934,"#circ  Pad hit",18,TColor::GetColor("#FFB180"),12,true);
            label(1410,934,"#diamond  Cluster",18,TColor::GetColor("#FF99CB"),12,true);
        }
        auto* head=new TPad("status","",.34,.92,.646,.999);
        head->SetFillColor(c.ink);
        head->Draw();
        auto* body=new TPad("view","",0,0,1,894./974);
        body->SetFillColor(kWhite);
        body->Draw();
        if (!gROOT->IsBatch()) {
            const char* captions[]={"< Event","Event >","< Track","Track >","Compare","Unsmeared","Smeared"};
            const char* commands[]={"lamps_display::Move(-1)","lamps_display::Move(1)",
                                    "lamps_display::MoveTrack(-1)","lamps_display::MoveTrack(1)",
                                    "lamps_display::View(0)","lamps_display::View(1)","lamps_display::View(2)"};
            for (int j=0;j<7;++j) {
                const double left=j<4 ? .648+.083*j+(j>=2?.012:0.) : .105+.079*(j-4);
                auto* button=new TButton(captions[j],commands[j],left,.936,left+.076,.978);
                button->SetFillColor(c.pale);
                button->SetTextColor(c.ink);
                button->SetTextSize(.43);
                button->SetBorderSize(0);
                button->Draw();
            }
        }
    }
    auto* head=static_cast<TPad*>(canvas->GetPrimitive("status"));
    head->cd();
    head->Clear();
    label(.5,.69,Form("%s    /    Event %d    /    Entry %lld of %lld    /    Zoom track %d",
                      e.mode->c_str(),*e.id,entry+1,entries,t.id),18,kWhite,22);
    if (e.tof.available) {
        for (int det : {0,1}) {
            const double x=det ? .55 : .26;
            TMarker m(x,.29,lamps_tof::marker[det]);
            const int color=TColor::GetColor(det ? "#83E2B2" : "#92C2FF");
            m.SetMarkerColor(color);
            m.SetMarkerSize(1.1);
            m.DrawClone();
            label(x+.035,.29,Form("%sTOF   %d",det?"F":"B",e.tof.count[det]),16,color,12,true);
        }
    } else label(.5,.29,"TOF hits unavailable",16,c.grid,22);
    auto* body=static_cast<TPad*>(canvas->GetPrimitive("view"));
    body->cd();
    body->Clear();
    body->Range(0,-114,1600,780);
    body->SetFillColor(compare ? c.rim : kWhite);
    if (compare) {
        auto row=[&](const char* name, double bottom, Hits& hits, const TrackView& track) {
            body->cd();
            auto* pad=new TPad(name,"",0,bottom,1,bottom+.499);
            pad->SetFillColor(kWhite);
            pad->Draw();
            pad->cd();
            pad->Range(0,333,1600,780);
            projections(pad,e.tof,hits,track,hits.reconstruct(),c,name);
        };
        row("Unsmeared",.501,e.original,t);
        row("Smeared",0,*e.smeared,st);
    } else {
        auto& hits=showSmeared ? *e.smeared : e.original;
        const auto& track=showSmeared ? st : t;
        const auto clusters=hits.reconstruct();
        line(748,-86,748,314,c.grid);
        line(1134,-86,1134,314,c.grid);
        line(30,333,1570,333,c.grid);
        projections(body,e.tof,hits,track,clusters,c,showSmeared ? "Smeared" : "Unsmeared");
        longitudinal(body,e.tof,hits,clusters,c);
        trackInfo(e,track,c);
        detail(body,hits,track,c);
    }
    canvas->cd();
    canvas->Modified();
    canvas->Update();
    DrawResiduals(e,t.id);
    return canvas;
}

void View(int mode) {
    if (mode<0 || mode>2) return;
    viewMode=mode;
    Show(current,currentTrack);
}

void Move(int offset) {
    if (entries>0) Show((current+offset+entries)%entries);
}

void SelectTrack(int id) {
    Show(current,id);
}

void MoveTrack(int offset) {
    const int n=static_cast<int>(trackChoices.size());
    if (!n) return;
    auto it=std::find(trackChoices.begin(),trackChoices.end(),currentTrack);
    int index=static_cast<int>(it-trackChoices.begin());
    if (index==n) index=offset>0 ? -1 : 0;
    SelectTrack(trackChoices[(index+offset+n)%n]);
}
} // namespace lamps_display
