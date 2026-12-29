#pragma once

#include "../../include/LAMPSPadGeometry.hh"
#include <iostream>
#include "Buttons.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TExec.h"
#include "TGraph.h"
#include "TH2Poly.h"
#include "TLatex.h"
#include "TMarker.h"
#include "TPad.h"
#include "TROOT.h"
#include "TString.h"

namespace lamps_pad_view {
using lamps_pad::Point;
using lamps_pad::axis;
using lamps_pad::table;
using lamps_pad::globalXY;

inline void report(double x,double y,const LAMPSPadAddress& p) {
  if (!p.valid()) std::cout<<"No pad at ("<<x<<", "<<y<<") mm\n";
  else std::cout<<"("<<x<<", "<<y<<") mm  sector = "<<p.sector<<", layer = "<<p.layer
                <<", row = "<<p.row<<", row0 = "<<p.row0
                <<", padIDLocal = "<<p.padIDLocal<<", planeBin = "<<p.planeBin()<<'\n';
}


/// Colors for the pad plane, highlighted sector, selected layer and individual pad.
struct Palette {
  int ink=TColor::GetColor("#13334B"), grey=TColor::GetColor("#45667C");
  int pale[2]={TColor::GetColor("#DFEAF2"),TColor::GetColor("#C8DBE9")};
  int blue[2]={TColor::GetColor("#80B7D3"),TColor::GetColor("#9BCBE0")};
  int layer=TColor::GetColor("#55C6AD"), pad=TColor::GetColor("#FFAE40");
  int dot=TColor::GetColor("#BB1741"), edge=TColor::GetColor("#547387");
};
inline TLatex* label(double x,double y,const TString& title,int color,
                  double size,int align=12,bool ndc=true,int font=42) {
  TLatex t;
  t.SetNDC(ndc); t.SetTextFont(font); t.SetTextSize(size);
  t.SetTextAlign(align); t.SetTextColor(color);
  auto text=t.DrawLatex(x,y,title.Data());
  text->SetBit(TObject::kCannotPick);
  return text;
}
inline void marker(double x,double y,int style,int color,double size) {
  TMarker m(x,y,style);
  m.SetMarkerColor(color); m.SetMarkerSize(size);
  m.DrawClone()->SetBit(TObject::kCannotPick);
}
/// Converts a click in either pad view into a new XY selection at fixed Z.
/// Each plot keeps its own handler when the detail histogram is replaced.
struct PadClick : TExec {
  double z;
  bool dragged=false;
  explicit PadClick(double zmm) : TExec("lamps_click",""), z(zmm) {
    SetBit(TObject::kCanDelete);
  }
  ~PadClick() override {} // Explicit definition for interpreted ROOT macros.
  void Exec(const char* = "") override;
};

inline void makePanel(TCanvas* canvas,bool zoom,double z) {
  canvas->cd();
  const double left=zoom ? .5 : 0.;
  auto pad=new TPad(zoom?"lamps_detail":"lamps_overview","",left,.06,left+.5,.86);
  pad->SetBit(TObject::kCanDelete);
  pad->SetMargin(.151,.049,.145,.055);
  pad->SetFillColor(kWhite); pad->SetTicks(1,1);
  pad->GetListOfExecs()->Add(new PadClick(z));
  pad->Draw();
}

inline void panel(TPad* pad,double x,double y,const LAMPSPadAddress& hit,
                  bool zoom,const Palette& col) {
  pad->cd();
  // Recolor the full plane in bin insertion order instead of rebuilding all polygons.
  auto map=zoom ? nullptr : static_cast<TH2Poly*>(pad->GetPrimitive("lamps_all"));
  const bool reuse=map!=nullptr;
  if(reuse) pad->GetListOfPrimitives()->Remove(map);
  pad->Clear();
  // Keep global X and Y in both views, with equal scales in mm.
  const double cx=zoom ? x : 0., cy=zoom ? y : 0.;
  const double r=zoom ? 21. : std::max(590.,1.09*std::max(std::abs(x),std::abs(y)));
  if(!reuse) {
    map=new TH2Poly(zoom?"lamps_near":"lamps_all","",cx-r,cx+r,cy-r,cy+r);
    map->SetDirectory(nullptr); map->SetStats(false);
    map->SetBit(TObject::kCanDelete);
    map->ChangePartition(zoom?12:90,zoom?12:90);
  }
  TIter bins(reuse ? map->GetBins() : nullptr);
  /// Position and signed row number of a label in the detail view.
  struct Tag {double x,y; int row;};
  std::vector<Tag> tags;
  for(int sector=1;sector<=lamps_pad::nSectors;++sector) {
    const Point d=axis[sector-1];
    const bool active=(sector==hit.sector);
    for(const auto& cell:table().cells) for(int sign:{-1,1}) {
      const auto a=cell.address(sector,sign);
      const bool same=active && a.layer==hit.layer;
      const bool chosen=same && a.row==hit.row;
      const int fill=chosen ? col.pad : same ? col.layer :
                     (active && !zoom ? col.blue[a.layer%2] : col.pale[a.layer%2]);
      if(reuse) {
        auto bin=static_cast<TH2PolyBin*>(bins());
        auto g=static_cast<TGraph*>(bin->GetPolygon());
        g->SetFillColor(fill); g->SetLineColor(fill);
        continue;
      }
      if(zoom) {
        const auto near=globalXY(cell.nominal,d,sign);
        if(std::abs(near.x-x)>r+20. || std::abs(near.y-y)>r+20.) continue;
      }
      double gx[6],gy[6],sx=0.,sy=0.;
      int n=0;
      double xmin=1.e6,ymin=1.e6,xmax=-1.e6,ymax=-1.e6;
      for(const auto& v:cell.vertices) {
        const Point w=globalXY(v,d,sign);
        gx[n]=w.x; gy[n]=w.y; sx+=w.x; sy+=w.y; ++n;
        xmin=std::min(xmin,w.x); xmax=std::max(xmax,w.x);
        ymin=std::min(ymin,w.y); ymax=std::max(ymax,w.y);
      }
      if(zoom && (xmin>cx+r || xmax<cx-r || ymin>cy+r || ymax<cy-r)) continue;
      gx[n]=gx[0];gy[n]=gy[0];
      auto g=new TGraph(n+1,gx,gy);
      g->SetName(Form("S%d_L%d_R%+d",sector,a.layer,a.row));
      g->SetFillColor(fill); g->SetFillStyle(1001);
      g->SetLineColor(zoom ? col.edge : fill); g->SetLineWidth(1);
      int bin=map->AddBin(g);
      map->SetBinContent(bin,a.planeBin());
      if(zoom && same && std::abs(sx/n-cx)<r-1.7 && std::abs(sy/n-cy)<r-1.7
          && std::hypot(sx/n-x,sy/n-y)>2.0)
        tags.push_back({sx/n,sy/n,a.row});
    }
  }
  map->GetXaxis()->SetTitle("x (mm)"); map->GetYaxis()->SetTitle("y (mm)");
  for(TAxis* ax:{map->GetXaxis(),map->GetYaxis()}) {
    ax->SetTitleFont(42); ax->SetLabelFont(42); ax->CenterTitle();
    ax->SetLabelSize(.029); ax->SetTitleSize(.032); ax->SetTickLength(.014);
    ax->SetLabelColor(col.ink); ax->SetTitleColor(col.ink); ax->SetNdivisions(505);
  }
  map->GetYaxis()->SetTitleOffset(1.8); map->GetXaxis()->SetTitleOffset(1.25);
  map->Draw(zoom?"FL":"F");
  if(!zoom) {
    for(int i=0;i<lamps_pad::nSectors;++i) {
      double u=.93*r*axis[i].x,v=.93*r*axis[i].y;
      if(std::hypot(x-u,y-v)>.08*r)
        label(u,v,Form("S%d",i+1),i+1==hit.sector ? col.ink : col.grey,.031,22,false,62);
    }
  } else {
    for(const auto& t:tags)
      label(t.x,t.y,Form("%+d",t.row),col.ink,.024,22,false,62);
    // ROOT 6.32 dereferences a null bin list in GetNumberOfBins() on empty maps.
    if(!map->GetBins() || map->GetBins()->IsEmpty())
      label(.55,.36,"No readout cells in this view",col.grey,.03,22);
  }
  marker(x,y,20,kWhite,2.2);
  marker(x,y,20,col.dot,1.55);
  if(zoom) pad->RedrawAxis();
  pad->Modified();
}
inline void selectPosition(TCanvas* canvas,double x,double y,double z,
                           const LAMPSPadAddress& hit) {
  const Palette c;
  auto position=static_cast<TLatex*>(canvas->GetPrimitive("lamps_position"));
  auto address=static_cast<TLatex*>(canvas->GetPrimitive("lamps_address"));
  auto ids=static_cast<TLatex*>(canvas->GetPrimitive("lamps_ids"));
  position->SetTitle(Form("(x, y, z) = (%.6g, %.6g, %.6g) mm",x,y,z));
  address->SetTextColor(hit.valid() ? c.ink : c.dot);
  address->SetTitle(hit.valid() ? Form("Sector %d    Layer %d    Row %+d",
                    hit.sector,hit.layer,hit.row) : "No pad at this position");
  ids->SetTitle(hit.valid() ? Form("Local pad ID = %d     Plane bin = %d     row0 = %d",
                hit.padIDLocal,hit.planeBin(),hit.row0) : "Outside active cells or in a gap");
  panel(static_cast<TPad*>(canvas->GetPrimitive("lamps_overview")),x,y,hit,false,c);
  panel(static_cast<TPad*>(canvas->GetPrimitive("lamps_detail")),x,y,hit,true,c);
  canvas->Modified();
}

inline void PadClick::Exec(const char*) {
  auto pad=gPad;
  if(!pad) return;
  const int event=pad->GetEvent();
  if(event==kButton1Down) dragged=false;
  if(event==kButton1Motion) dragged=true;
  if(event!=kButton1Up || dragged) return;

  // ROOT reports canvas pixels, including the subplot offset and margins.
  const double x=pad->AbsPixeltoX(pad->GetEventX());
  const double y=pad->AbsPixeltoY(pad->GetEventY());
  if(x<pad->GetUxmin() || x>pad->GetUxmax() ||
     y<pad->GetUymin() || y>pad->GetUymax()) return;

  const auto hit=FindLAMPSPad(x,y,z);
  report(x,y,hit);
  TVirtualPad::TContext context;
  selectPosition(pad->GetCanvas(),x,y,z,hit);
}
} // namespace lamps_pad_view

// Reuse one canvas. Pass an empty filename to draw without saving.
inline TCanvas* DrawLAMPSPad(double x,double y,double z=0.,const char* output="") {
  namespace draw = lamps_pad_view;
  if(!std::isfinite(x) || !std::isfinite(y) || std::max(std::abs(x),std::abs(y))>1.e7) {
    std::cerr<<"Position outside display range.\n"; return nullptr;
  }
  const auto hit=FindLAMPSPad(x,y,z);
  const draw::Palette c;
  auto canvas=dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("cLAMPSLookup"));
  if(!canvas) canvas=new TCanvas("cLAMPSLookup","LAMPS TPC pad lookup",1440,900);
  else canvas->Clear();
  canvas->SetCanvasSize(1440,900); canvas->SetFillColor(kWhite);
  canvas->cd(); canvas->Range(0,0,1,1);
  draw::label(.043,.949,"LAMPS TPC   /   Pad lookup",c.ink,.038,12,true,62);
  draw::label(.974,.948,"",c.grey,.027,32)->SetName("lamps_position");
  draw::label(.075,.879,"Full pad plane",c.ink,.027,12,true,62);
  draw::label(.476,.879,"Click either plot to select",c.grey,.023,32);
  draw::label(.575,.879,"Pad detail",c.ink,.027,12,true,62);
  draw::label(.975,.879,"",c.ink,.026,32,true,62)->SetName("lamps_address");
  draw::marker(.085,.039,20,c.dot,1.45);
  draw::label(.098,.039,"Position",c.ink,.022);
  draw::marker(.215,.039,21,c.layer,1.55);
  draw::label(.228,.039,"Selected layer",c.ink,.022);
  draw::marker(.365,.039,21,c.pad,1.55);
  draw::label(.378,.039,"Selected pad",c.ink,.022);
  draw::label(.975,.039,"",c.ink,.023,32,true,62)->SetName("lamps_ids");
  if(!canvas->GetAutoExec()) canvas->ToggleAutoExec();
  draw::makePanel(canvas,false,z);
  draw::makePanel(canvas,true,z);
  draw::selectPosition(canvas,x,y,z,hit);
  canvas->cd();
  canvas->Update();
  if(output && *output) canvas->SaveAs(output);
  return canvas;
}
