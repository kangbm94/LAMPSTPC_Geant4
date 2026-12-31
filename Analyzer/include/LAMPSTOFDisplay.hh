#ifndef LAMPS_TOF_DISPLAY_HH
#define LAMPS_TOF_DISPLAY_HH

// Shared ROOT overlays for TPCHitSmearingDiagnostics.C and DisplayTPC.C.
// Positions in mm, global times in ns and deposits in eV.
#include "TColor.h"
#include "TGraph.h"
#include "TMarker.h"
#include "TString.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <vector>

namespace lamps_tof {
constexpr double extent = 760.;
constexpr int slots = 48;
constexpr int marker[] = {21, 22}; // square (barrel), triangle (forward)

inline int Color(int detector)
{
    return TColor::GetColor(detector ? "#007344" : "#185BB3");
}

inline bool Installed(int detector, int segment)
{
    return segment >= 0 && segment < slots &&
           (detector == 1 || (detector == 0 && segment != 41 && segment != 42 &&
                              segment != 46 && segment != 47));
}

/// One recorded TOF hit with its detector, segment, track ID, position, time and energy deposit.
struct Hit {
    int detector, segment, track;
    double x, y, z, time, edep;
};

/// Groups the TOF hits for one entry and marks the fired bars in each detector.
struct Event {
    bool available = false;
    std::vector<Hit> hits;
    int count[2] = {};
    bool fired[2][slots] = {};
};

/// Binds optional TOF branches before entry selection and distinguishes a missing
/// detector record from a recorded event with zero hits.
struct Reader {
    TTreeReaderValue<std::vector<int>> detector, segment, track;
    TTreeReaderValue<std::vector<double>> x, y, z, time, edep;
    explicit Reader(TTreeReader& r)
        : detector(r,"TOFDetector"), segment(r,"TOFSegment"), track(r,"TOFTrackID"),
          x(r,"TOFX"), y(r,"TOFY"), z(r,"TOFZ"), time(r,"TOFTime"), edep(r,"TOFEdep") {}

    static std::unique_ptr<Reader> Bind(TTree& tree, TTreeReader& r)
    {
        if (!tree.GetBranch("TOFDetector")) return nullptr;
        for (const char* name : {"TOFSegment","TOFTrackID","TOFX","TOFY","TOFZ","TOFTime","TOFEdep"}) {
            if (!tree.GetBranch(name)) {
                std::cerr << "TOF overlay unavailable. Missing " << name << '\n';
                return nullptr;
            }
        }
        return std::make_unique<Reader>(r);
    }

    Event Read()
    {
        Event result;
        const auto n = detector->size();
        if (segment->size()!=n || track->size()!=n || x->size()!=n || y->size()!=n ||
            z->size()!=n || time->size()!=n || edep->size()!=n) {
            std::cerr << "Inconsistent TOF hit vectors. Skipping TOF hits.\n";
            return result;
        }
        for (size_t i=0; i<n; ++i) {
            const int det=detector->at(i), bar=segment->at(i);
            if (!Installed(det,bar) || !std::isfinite(x->at(i)) || !std::isfinite(y->at(i)) ||
                !std::isfinite(z->at(i)) || !std::isfinite(time->at(i)) || !std::isfinite(edep->at(i))) {
                std::cerr << "Invalid TOF hit at index " << i << ". Skipping TOF hits.\n";
                return {};
            }
            result.hits.push_back({det,bar,track->at(i),x->at(i),y->at(i),z->at(i),time->at(i),edep->at(i)});
            ++result.count[det];
            result.fired[det][bar]=true;
        }
        result.available=true;
        return result;
    }
};

/// Projects a scintillator bar from the Geant4 geometry into XY. Local u spans
/// the bar width and v runs radially outward. The two forward planes project together.
struct Bar {
    std::array<double,5> x, y;
    Bar(int detector, int segment)
    {
        const bool cut = segment >= 41;
        const double inner = detector ? 182.45 : 702.;
        const double outer = detector ? (cut ? 632.45 : 682.45) : 712.;
        const double a = detector ? 12. : 45.;
        const double b = detector && cut ? 41.7 : 45.;
        const double u[] = {-a,a,b,-b,-a}, v[] = {inner,inner,outer,outer,inner};
        const double angle = (segment+4)*2.*std::acos(-1.)/slots;
        const double c = std::cos(angle), s = std::sin(angle);
        for (int i=0; i<5; ++i) {
            x[i]=u[i]*c+v[i]*s;
            y[i]=u[i]*s-v[i]*c;
        }
    }
};

inline void DrawBars(const Event& event, double cx=0., double cy=0., double half=extent)
{
    for (int det : {1,0}) for (int i=0; i<slots; ++i) {
        if (!Installed(det,i)) continue;
        const Bar bar(det,i);
        const auto outside = [half](const auto& values,double center) {
            return *std::min_element(values.begin(),values.end()) > center+half ||
                   *std::max_element(values.begin(),values.end()) < center-half;
        };
        if (outside(bar.x,cx) || outside(bar.y,cy)) continue;
        const bool active = event.fired[det][i];
        auto* shape = new TGraph(5,bar.x.data(),bar.y.data());
        shape->SetName(Form("%sTOFSegment%d",det?"F":"B",i));
        shape->SetBit(TObject::kCanDelete);
        shape->SetBit(TObject::kCannotPick);
        if (det) {
            shape->SetFillColorAlpha(TColor::GetColor(active ? "#52CE90" : "#DCEEE7"),.5);
            shape->SetLineColor(active ? Color(1) : TColor::GetColor("#BCD6CC"));
        } else {
            shape->SetFillColor(active ? Color(0) : TColor::GetColor("#A4BBD5"));
            shape->SetLineColor(active ? Color(0) : TColor::GetColor("#617D9F"));
        }
        shape->SetLineWidth(active ? 2 : 1);
        shape->Draw("FL SAME");
    }
}

inline void Mark(int detector, double x, double y, double size=1.)
{
    TMarker point(x,y,marker[detector]);
    for (int ink : {int(kWhite),Color(detector)}) {
        point.SetMarkerColor(ink);
        point.SetMarkerSize(size+(ink==kWhite ? .45 : 0.));
        auto* mark=point.DrawClone();
        mark->SetBit(TObject::kCannotPick);
        mark->SetBit(TObject::kCanDelete);
    }
}

inline void DrawHits(const Event& event, double cx=0., double cy=0., double half=extent, int track=0)
{
    // Each hit has its own energy-weighted position, even on a shared bar.
    for (const auto& h : event.hits)
        if ((!track || h.track==track) && std::abs(h.x-cx)<=half && std::abs(h.y-cy)<=half)
            Mark(h.detector,h.x,h.y,half<extent ? 1.6 : 1.15);
}
} // namespace lamps_tof
#endif
