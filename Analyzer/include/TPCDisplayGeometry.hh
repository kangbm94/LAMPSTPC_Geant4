#pragma once
#include "../../include/LAMPSPadGeometry.hh"
#include "TGraph.h"
#include "TEllipse.h"
#include "TLine.h"
#include <algorithm>
#include <cmath>

/// Draw the TPC outline and clipped pad polygons for the global and zoomed XY views.
namespace lamps_display {
inline void DrawTPCOutline(int grid,int rim)
{
    constexpr double inner=lamps_pad::innerRadius;
    for (double r:{inner,200.,300.,400.,500.}) {
        TEllipse ring(0,0,r,r);
        ring.SetFillStyle(0);
        ring.SetLineColor(r==inner ? rim:grid);
        ring.DrawClone()->SetBit(TObject::kCannotPick);
    }
    const double half=std::acos(-1.)/lamps_pad::nSectors, outer=lamps_pad::top/std::cos(half);
    for (int i=0;i<lamps_pad::nSectors;++i) {
        const double a=(2*i+1)*half,b=a+2*half;
        const double x=outer*std::cos(a),y=outer*std::sin(a);
        TLine line;
        line.SetLineColor(grid);
        line.DrawLine(inner*std::cos(a),inner*std::sin(a),x,y)->SetBit(TObject::kCannotPick);
        line.SetLineColor(rim);
        line.DrawLine(x,y,outer*std::cos(b),outer*std::sin(b))->SetBit(TObject::kCannotPick);
    }
}

// All XY zooms use the same clipped pad polygons. Each view supplies its colors.
template<class Style>
void DrawPadPlane(double cx,double cy,double half,Style style)
{
    namespace pads=lamps_pad;
    for (int sector=1;sector<=pads::nSectors;++sector) {
        const auto axis=pads::axis[sector-1];
        for (const auto& cell:pads::table().cells) for (int sign:{-1,1}) {
            double x[6],y[6];
            int n=0;
            for (const auto& vertex:cell.vertices) {
                const auto p=pads::globalXY(vertex,axis,sign);
                x[n]=p.x;
                y[n++]=p.y;
            }
            if (*std::max_element(x,x+n)<cx-half || *std::min_element(x,x+n)>cx+half ||
                *std::max_element(y,y+n)<cy-half || *std::min_element(y,y+n)>cy+half) continue;
            const auto pad=cell.address(sector,sign);
            x[n]=x[0];
            y[n]=y[0];
            auto* outline=new TGraph(n+1,x,y);
            outline->SetName(Form("S%d_L%d_R%+d",sector,pad.layer,pad.row));
            outline->SetBit(TObject::kCanDelete);
            outline->SetBit(TObject::kCannotPick);
            style(*outline,pad);
            outline->Draw("FL SAME");
        }
    }
}
}
