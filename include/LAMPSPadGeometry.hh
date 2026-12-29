#pragma once

// Shared, graphics-free pad geometry. All coordinates are in millimetres.
// Geometry follows LAMPSPadPlane.C, including clipped corner and edge cells.
// Reference: github.com/lilak-project/lamps, revision 218b530aba891bb89c433e9487b9f388ff26dd6d
// detector/LTPadPlane.{h,cpp}, common/LAMPS_TPC_PAD_info_11_lilak.
// Straight drift parallel to Z. No Z acceptance cut, diffusion, charge sharing
// or copper gaps within a readout cell. Project to the pad plane before lookup
// if your electron transport model includes transverse drift.

#include <algorithm>
#include <cmath>
#include <iterator>
#include <vector>

namespace lamps_pad {
// Dimensions in mm. Readout cells occupy a full pitch, while the sensitive
// volume in full sampling mode spans only the physical pad length.
inline constexpr double innerRadius=105., top=503.5;
inline constexpr double padWidth=3., padLength=10., pitch=3.5, step=10.5;
constexpr double layerInnerRadius(int layer) { return innerRadius+layer*step; }
constexpr double layerRadius(int layer) { return layerInnerRadius(layer)+0.5*padLength; }

struct Point { double x,y; };
inline constexpr double h=0.7071067811865475244;
inline constexpr Point axis[]={{0,-1},{-h,-h},{-1,0},{-h,h},{0,1},{h,h},{1,0},{h,-h}};
inline constexpr int nSectors=std::size(axis);

// Instrumented rows on one side of the sector centerline, inner to outer.
inline constexpr int half[]={
  12,13,14,16,17,18,19,20,21,22,24,25,26,27,
  28,29,31,32,33,34,35,36,37,39,40,41,42,43,
  44,45,47,48,49,50,51,52,53,55,40,23,13,5
};
// Only the outermost layers have missing central columns and inward-shifted
// nominal map centers. Counts are per half-sector, in the same order as half.
struct PartialLayer { int skipped, shifted; };
inline constexpr PartialLayer partial[]={{16,5},{34,3},{45,2},{54,2}};
inline constexpr int nLayers=std::size(half);
inline constexpr int nFullLayers=nLayers-static_cast<int>(std::size(partial));

constexpr bool validLayer(int l) { return l>=0 && l<nLayers; }
constexpr bool validAddress(int sector,int l,int row) {
  return sector>=1 && sector<=nSectors && validLayer(l) &&
         row!=0 && row>=-half[l] && row<=half[l];
}
constexpr bool isFullLayer(int l) { return l<nFullLayers; }
constexpr int skip(int l) { return isFullLayer(l) ? 0 : partial[l-nFullLayers].skipped; }
// Column counts include gaps for angular spans and circular neighbor searches.
constexpr int padsInSectorLayer(int l) { return 2*half[l]; }
constexpr int columnsPerSector(int l) { return padsInSectorLayer(l)+2*skip(l); }
constexpr int columnsPerRing(int l) { return nSectors*columnsPerSector(l); }
inline constexpr int padsPerSector=[] {
  int count=0;
  for (int l=0;l<nLayers;++l) count+=padsInSectorLayer(l);
  return count;
}();
inline constexpr int nPads=nSectors*padsPerSector;
} // namespace lamps_pad

struct LAMPSPadAddress {
  int sector = -1;     // map sector 1..8: 1=-Y, 3=-X, 5=+Y, 7=+X
  int layer = -1;      // zero-based, increasing outward
  int row = 0;         // signed LILAK row: -N,...,-1,+1,...,+N
  int row0 = -1;       // 0..2N-1 in order of increasing local x
  int padIDLocal = -1; // zero-based within this sector
  bool valid() const { return lamps_pad::validAddress(sector,layer,row); }
  int planeBin() const { // full-plane TH2Poly in LAMPSPadPlane.C
    return valid() ? (sector-1)*lamps_pad::padsPerSector + padIDLocal + 1 : -1;
  }
};

namespace lamps_pad {
inline Point globalXY(Point local,Point d,int sign) {
  return {local.y*d.x + sign*local.x*d.y, local.y*d.y - sign*local.x*d.x};
}

inline double arc(double r,double x) { return std::sqrt(r*r-x*x); }
struct Cell {
  int layer,j,offset; // j is one-based within a half-layer
  std::vector<Point> vertices;
  Point nominal;

  Cell(int l,int k,int start) : layer(l),j(k),offset(start) {
    const int column=skip(l)+k-1;
    const double a=column*pitch,b=a+pitch;
    const double ri=layerInnerRadius(l), ro=ri+step;
    const double slope=1.+std::sqrt(2.);
    constexpr double edge=padWidth/2.;
    auto side=[=](double x){return slope*(x+edge);};
    auto intersect=[=](double r){
      const double m=slope*slope;
      return (std::sqrt((1.+m)*r*r-edge*edge*m)-edge*m)/(1.+m);
    };
    const bool last=l==nLayers-1 || column<skip(l+1);
    auto upper=[=](double x){return last ? top : std::min(top,arc(ro,x));};
    vertices={{b,upper(b)},{a,upper(a)},{a,arc(ri,a)},{b,arc(ri,b)}};
    if (vertices[3].y<side(b)) {
      if (b>intersect(ro)) {
        const double x=intersect(ro);
        vertices={{x,side(x)},{a,upper(a)},{a,side(a)}};
      } else if (vertices[2].y<side(a)) {
        vertices[2].y=side(a);
        vertices[3].y=side(b);
      } else {
        const double x=intersect(ri);
        vertices[3]={x,side(x)};
        if (k==half[l]) {
          const double t=intersect(ro);
          vertices[0]={t,side(t)};
        } else vertices.push_back({b,side(b)});
      }
    }
    if (vertices[0].y>top) vertices[0]={top/slope-edge,top};

    // Nominal coordinates are used only by the separate map check below.
    const double x=(a+b)/2., r=layerRadius(l);
    const double scale=(!isFullLayer(l) && k<=partial[l-nFullLayers].shifted) ? (r-3.)/r : 1.;
    nominal={x*scale,arc(r,x)*scale};
  }

  bool contains(double x,double y) const {
    // Include edges. A shared boundary is assigned to the first matching
    // cell in increasing (layer, absolute row) order.
    bool inside=false;
    Point a=vertices.back();
    for (const Point& b:vertices) {
      const double cross=(b.x-a.x)*(y-a.y)-(b.y-a.y)*(x-a.x);
      if (std::abs(cross)<1.e-9 &&
          (x-a.x)*(x-b.x)+(y-a.y)*(y-b.y)<=1.e-9) return true;
      if ((a.y>y)!=(b.y>y) && (cross>0)==(b.y>a.y)) inside=!inside;
      a=b;
    }
    return inside;
  }

  LAMPSPadAddress address(int sector,double u) const {
    LAMPSPadAddress p;
    p.sector=sector;
    p.layer=layer;
    p.row=(u<0 ? -j : j);
    p.row0=half[layer]+(u<0 ? -j : j-1);
    p.padIDLocal=offset+p.row0;
    return p;
  }
};

// Cache only one half-sector. The rectangular buckets accelerate the
// search without approximating the pad edges or assuming uniform phi.
struct Lookup {
  // Allow a guard bucket at the outer edges for lookup tolerances.
  static constexpr int nx=[] {
    int width=0;
    for (int l=0;l<nLayers;++l) width=std::max(width,columnsPerSector(l)/2);
    return width+2;
  }();
  static constexpr int ny=int(top/step)+2;
  std::vector<Cell> cells;
  std::vector<int> bucket[nx][ny];

  Lookup() {
    cells.reserve(padsPerSector/2);
    int offset=0;
    for (int l=0;l<nLayers;++l) {
      for (int j=1;j<=half[l];++j) {
        cells.emplace_back(l,j,offset);
        const Cell& c=cells.back();
        double xmin=c.nominal.x,xmax=xmin,ymin=c.nominal.y,ymax=ymin;
        for (const Point& p:c.vertices) {
          xmin=std::min(xmin,p.x); xmax=std::max(xmax,p.x);
          ymin=std::min(ymin,p.y); ymax=std::max(ymax,p.y);
        }
        const int lastX=std::min(nx-1,int((xmax+.002)/pitch));
        const int lastY=std::min(ny-1,int((ymax+.002)/step));
        for (int i=std::max(0,int((xmin-.002)/pitch));i<=lastX;++i)
          for (int k=std::max(0,int((ymin-.002)/step));k<=lastY;++k)
            bucket[i][k].push_back(int(cells.size())-1);
      }
      offset+=padsInSectorLayer(l);
    }
  }

  LAMPSPadAddress find(double x,double y,bool mapOnly) const {
    if (!std::isfinite(x) || !std::isfinite(y) ||
        std::abs(x)>top+1.e-9 || std::abs(y)>top+1.e-9) return {};
    for (int i=0;i<nSectors;++i) {
      const Point d=axis[i];
      const double v=x*d.x+y*d.y; // outward along sector
      if (v<0. || v>top+1.e-9) continue;
      const double u=x*d.y-y*d.x; // transverse, positive to local right
      const double a=std::abs(u);
      if (a>=nx*pitch || a>v*(std::sqrt(2.)-1.)+1.) continue;
      for (int id:bucket[int(a/pitch)][int(v/step)]) {
        const Cell& c=cells[id];
        if (mapOnly) {
          const double dx=a-c.nominal.x,dy=v-c.nominal.y;
          if (dx*dx+dy*dy<=1.e-6) return c.address(i+1,u);
        } else if (c.contains(a,v)) return c.address(i+1,u);
      }
    }
    return {};
  }
};
inline const Lookup& table() { static const Lookup t; return t; }
} // namespace lamps_pad

// Use this for hits. Both drift signs give the same projected coordinates.
// At u=0 choose the positive side. An invalid address has layer=-1 and row=0.
inline LAMPSPadAddress FindLAMPSPad(double x,double y,double z=0.) {
  (void)z;
  return lamps_pad::table().find(x,y,false);
}

// For checking nominal map coordinates ONLY (1 micrometre tolerance).
// 304 tabulated positions fall outside their clipped cell boundaries.
// Do not use this as a fallback for hits in the gaps.
inline LAMPSPadAddress FindLAMPSMapCenter(double x,double y) {
  return lamps_pad::table().find(x,y,true);
}
