#ifndef LAMPS_PAD_LOOKUP_C
#define LAMPS_PAD_LOOKUP_C
// Interactive ROOT 6 viewer. Run from the project root.
//   root -l LAMPSPadLookup.C   // left-click either plot to select (x,y)
//   Click the detail plot to refine the position. Z stays fixed.
//   root -l -b -q 'LAMPSPadLookup.C(10.,200.,-300.)'
//   .L LAMPSPadLookup.C
//   DrawLAMPSPad(10.,200.,-300.);  // interactive only
//   DrawLAMPSPad(10.,200.,-300.,"hit.pdf");  // also save a file
//   auto p = FindLAMPSPad(x,y,z);  // mm in the TPC coordinate system
//   if (p.valid()) { /* use p.sector, p.layer, p.row */ }
//
#include "Analyzer/include/LAMPSPadView.hh"

// Batch mode saves a snapshot. Interactive clicks only update the display.
inline void LAMPSPadLookup(double x=10.,double y=200.,double z=-300.,
                           const char* output=nullptr) {
  lamps_pad_view::report(x,y,FindLAMPSPad(x,y,z));
  if(!output && gROOT->IsBatch()) output="LAMPSPadLookup.png";
  DrawLAMPSPad(x,y,z,output);
}
#endif
