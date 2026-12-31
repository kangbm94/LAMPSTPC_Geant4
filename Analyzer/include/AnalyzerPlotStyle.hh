#pragma once

#include "TColor.h"
#include "TExec.h"
#include "TH1.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TVirtualPad.h"
#include <string>

namespace analyzer {
// Leave ROOT's palette alone unless a run explicitly selects one.
inline int colorPalette = 0;

inline void PlotHeader(const std::string& title,const std::string& details,double height)
{
    TLatex header;
    header.SetNDC();
    header.SetTextAlign(22);
    header.SetTextFont(42);
    header.SetTextSize(27./height);
    header.DrawLatex(.5,1.-28./height,title.c_str());
    header.SetTextSize(18./height);
    header.DrawLatex(.5,1.-61./height,details.c_str());
}

// The palette is global in ROOT. Select it again when a saved canvas is
// redrawn in a fresh ROOT session, before the histogram paints its bins.
inline void DrawColorMap(TH1& h)
{
    if (colorPalette) gStyle->SetPalette(colorPalette);
    h.SetContour(100);
    auto* copy=h.DrawCopy("COLZ");
    if (!colorPalette) return;
    const auto command="gStyle->SetPalette("+std::to_string(colorPalette)+");";
    auto* palette=new TExec("visualPalette",command.c_str());
    palette->SetBit(TObject::kCanDelete);
    gPad->GetListOfPrimitives()->AddBefore(copy,palette);
}
}
