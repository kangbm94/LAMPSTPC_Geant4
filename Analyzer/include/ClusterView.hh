#pragma once
#include "TPCClusterStudy.hh"
#include "LAMPSTOFDisplay.hh"
#include "TCanvas.h"
#include "TH2D.h"
#include "TProfile.h"
#include <array>
#include <memory>
#include <string>

namespace pad_view {
void Global();
void Charge();
void Drift();
void Diffusion();
TCanvas* Open(const std::string& file,Long64_t entry,int cluster,double maxZSpan,
              bool crossSectors,const std::string& source);
}

namespace pad_view::detail {
constexpr double W=1600, H=920;
constexpr int rows=10, listRows=8;
constexpr double halfZoom=50.;
/// Ordered raw hit positions for one simulated track in the cluster inspector.
struct TrackPath {
    /// Raw hit position in detector coordinates (mm).
    struct Point { double x,y,z; };
    int id;
    std::vector<Point> points;
    Point Midpoint() const;
};
struct ChargeSample;
struct DriftStudy;
/// Maintains the current event, selected cluster, zoom and diagnostic list across display callbacks.
struct Inspector : TPCClusterStudy {
    std::shared_ptr<ChargeSample> charge;
    std::shared_ptr<DriftStudy> drift;
    std::string file,prefix,simulation;
    Long64_t entry=0,entries=0;
    int event=0,page=0;
    double low=0.,high=0.;
    bool fullZ=false;

    lamps_tof::Event tof;
    std::vector<double> rawX,rawY,rawZ;
    std::vector<TrackPath> tracks;
    int track=-1;
    double zoomX=0.,zoomY=0.;
    bool Inside(double x,double y) const {
        return std::abs(x-zoomX)<=halfZoom && std::abs(y-zoomY)<=halfZoom;
    }
    bool InView() const {
        return selected>=0 && Inside(clusters[selected].x,clusters[selected].y);
    }
    void Center();
    bool hasRaw=false,hasLinks=false,mcLinks=false;
    int overlay=3, listPage=0; // raw and pad overlays are independent bits
    enum ListMode { Repeats, Span, Gap } mode=Repeats;
    std::vector<int> order,rowGroup;
    void Rank();
    void Read(Long64_t index,int id=-1);
};
extern Inspector s;

/// Common axes for the positive-Z plot and all drift intervals.
struct ChargeMap {
    TH2D counts{"padCharge",";x_{cluster} - x_{pad}  (mm);Q_{pad} / Q_{cluster};Pads",
                61,-15.25,15.25,51,-.01,1.01};
    TProfile mean{"meanPadCharge","",61,-15.25,15.25};
    ChargeMap() {
        counts.SetDirectory(nullptr);
        mean.SetDirectory(nullptr);
    }
    void Fill(const TPCClusterStudy::ChargeDistribution& shares) {
        for (const auto& pad:shares.pads) {
            counts.Fill(pad.dx,pad.fraction);
            mean.Fill(pad.dx,pad.fraction);
        }
    }
};

/// Cache the distribution while moving between clusters in one block of entries.
struct ChargeSample : ChargeMap {
    static constexpr Long64_t blockSize=100;
    // Apply the drift selection to the full cluster, preserving its charge fractions.
    static bool PassesZ(const TPCHitCluster& cluster) { return cluster.z>0.; }
    Long64_t first, end;
    TPCHitClustering policy;
    bool hasCounts=false, hasEnergy=false;
    bool hasTruth=false;
    std::vector<std::vector<bool>> protons;
    ChargeSample(Long64_t start,const Inspector& view);
    bool IsProton(Long64_t entry,int cluster) const {
        const auto& flags=protons.at(entry-first);
        return cluster>=0 && size_t(cluster)<flags.size() && flags[cluster];
    }
};

/// Equal-size random samples of whole proton clusters, grouped by drift distance.
struct DriftStudy {
    static constexpr Long64_t blockSize=1000;
    static constexpr int intervals=6, width=200;
    static constexpr unsigned seed=41723;
    struct Bin : ChargeMap {
        size_t available=0, used=0;
        double sumPeak=0.;
    };
    std::array<Bin,intervals> bins;
    Long64_t first, end;
    TPCHitClustering policy;
    bool hasTruth=false;
    size_t perBin=0;
    static int Interval(double distance);
    DriftStudy(Long64_t start,const Inspector& view);
    void SaveTable(const std::string& path) const;
};

/// Shared ROOT colors for the global event view and the local cluster inspection panels.
struct Colors {
    int navy=TColor::GetColor("#102D43"), ink=TColor::GetColor("#15374D"),
        muted=TColor::GetColor("#506D80"), line=TColor::GetColor("#D4E1E8"),
        faint=TColor::GetColor("#F3F7FA"), other=TColor::GetColor("#819BAD"),
        member=TColor::GetColor("#007E79"), band=TColor::GetColor("#D9F3EB"),
        near=TColor::GetColor("#C3500E"), pale=TColor::GetColor("#FFE7D2"),
        center=TColor::GetColor("#6A3EC0"), mint=TColor::GetColor("#92F2DC");
};

void Text(double x,double y,const char* str,int size,int color,int align=12,bool bold=false);
void Box(double x,double y,double u,double v,int fill);
void Line(double x,double y,double u,double v,int color,int style=1);
void Dot(double x,double y,int color,int style,double size);
void Button(TCanvas* c,const char* title,const char* cmd,int x,int y,int width,int fill);
void Axes(TPad* p,double x,double y,double u,double v,const char* tx,const char* ty,const Colors& c);
TCanvas* EventCanvas();
void DrawEvent();
TCanvas* DrawCharge(bool open=false);
std::string SimulationFile();
TCanvas* DrawDiffusion(const std::string& table="");
TCanvas* DrawDrift(bool open=false);
} // namespace pad_view::detail
