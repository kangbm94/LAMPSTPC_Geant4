/// @file
/// @brief Show the pad at the requested XY position and report its address.

#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "LAMPSPadView.hh"

namespace analyzer {
void PadLookup(const Run& r)
{
    const auto& p=r.params;
    lamps_pad_view::report(p.x,p.y,FindLAMPSPad(p.x,p.y,p.z));
    DrawLAMPSPad(p.x,p.y,p.z,r.output.c_str());
}
}
