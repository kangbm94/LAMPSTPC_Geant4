/// @file
/// @brief Show a track before and after cluster recovery, centered on an added or removed cluster.
/// Use the original tracking file recorded in the refit output or supply its path explicitly.

// From build/: root -l 'Analyzer/exe/src/DisplayRefitTPC.C("Out/mixed_refit.root",3801,14)'
#include "../../include/LoadAnalyzer.hh"

namespace refit_view {
using namespace tpc_view;

std::string DrawPair(const char* file, Long64_t entry, int index, const char* output,
                     const char* original, int focus)
{
    TDirectory::TContext context;
    TFile input(file,"READ");
    auto* source=input.Get<TNamed>("beforeRefit");
    auto* tree=input.Get<TTree>("tree");
    if (!input.Get("refit") || !tree) return "Expected a file with cluster recovery enabled";
    if (!source && !*original) return "Supply the propagation-off file as argument five";
    if (entry<0 || entry>=tree->GetEntries()) return "Entry outside refitted file";
    namespace fs=std::filesystem;
    fs::path before=*original ? original : source->GetTitle();
    if (!*original && !fs::is_regular_file(before)) before=fs::path(file).parent_path()/before.filename();
    if (!fs::is_regular_file(before)) return "Supply the original tracking file as argument five";

    State old,now;
    old.event=Load(before.string(),entry,"");
    now.event=Load(file,entry,"");
    const auto& a=old.event;
    const auto& b=now.event;
    if (a.id!=b.id || a.cx!=b.cx || a.cy!=b.cy || a.cz!=b.cz || a.tracks.size()!=b.tracks.size())
        return "Different events or clusters in the two files";
    if (index<0 || size_t(index)>=b.tracks.size()) return "Invalid track index";
    I changed;
    for (size_t i=0;i<b.owner.size();++i)
        if ((a.owner[i]==index)!=(b.owner[i]==index)) changed.push_back(i);
    if (changed.empty()) return "No clusters changed on this track";
    if (focus<0) focus=changed.front();
    if (std::find(changed.begin(),changed.end(),focus)==changed.end()) return "Choose an added or removed cluster";
    const bool added=b.owner[focus]==index;
    old.selected=now.selected=index;
    old.x=now.x=b.cx[focus];
    old.y=now.y=b.cy[focus];
    const auto pad=FindLAMPSPad(now.x,now.y);
    const Colors c;
    auto* canvas=dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsRefit"));
    if (canvas) canvas->Clear();
    else canvas=new TCanvas("lampsRefit","LAMPS TPC refit comparison",width,height);
    canvas->SetCanvasSize(width,height);
    canvas->SetFillColor(kWhite);
    canvas->Range(0,0,width,height);
    auto* header=Panel(canvas,"refitHeader",0,762,width,68,c.navy);
    header->cd();
    header->Range(0,0,width,68);
    Text(26,34,"LAMPS   /   TPC refit",24,kWhite,12,true);
    Text(340,34,Form("Event %d     /     Track %d     /     %s",b.id,index,b.tracks[index].method.c_str()),19,kWhite);
    Text(1570,34,Form("Cluster %d     /     Z = %.2f mm",focus,b.cz[focus]),19,kWhite,32);
    const int highlight=TColor::GetColor(added ? "#007347" : "#B34124");
    for (int i=0;i<3;++i) {
        const int left=10+530*i;
        const State& state=i==1 ? old : now;
        const auto& t=state.event.tracks[index];
        canvas->cd();
        Text(left+26,722,i==0 ? "Event after refit" : i==1 ? "Before refit" : "After refit",22,c.navy,12,true);
        if (i) {
            Text(left+26,687,Form("%zu clusters     R = %.2f mm     #chi^{2} / ndf = %.2f / %d",
                                   t.points.size(),t.helix.radius,t.chi2,t.ndf),17,c.text);
        } else Text(left+26,687,Form("%zu tracks     %zu clusters",b.tracks.size(),b.cx.size()),17,c.text);
        auto* panel=Panel(canvas,Form("refitPanel%d",i),left,153,520,520,kWhite);
        panel->SetMargin(.12,.025,.116,.029);
        panel->SetTicks(1,1);
        Plane(panel,i!=0,pad,c,state);
        if (i) {
            // Keep the same measured centroid visible in both panels.
            Graph({now.x},{now.y},i==1 ? c.muted : highlight,24,3.8);
            Graph({now.x},{now.y},i==1 ? c.muted : highlight,24,4.1);
        }
        canvas->cd();
        const int owner=state.event.owner[focus];
        Text(left+26,125,i==0 ? "Box shows the 100 #times 100 mm detail" :
             owner<0 ? Form("Cluster %d unassigned",focus) :
                       Form("Cluster %d on track %d",focus,owner),18,i==2 ? highlight : c.muted,12,true);
    }
    Line(32,88,1568,88,c.rule);
    auto key=[](double x,int color,int shape,const char* label) {
        TMarker m(x,45,shape);
        m.SetMarkerColor(color); m.SetMarkerSize(1.6); m.DrawClone();
        Text(x+23,45,label,17,color,12,true);
    };
    key(50,c.raw,20,"Raw hit");
    key(245,c.pad,24,"Smeared pad hit");
    key(510,c.cluster,33,"Cluster");
    Line(690,45,743,45,c.fit,3);
    Text(760,45,"Selected helix",17,c.fit,12,true);
    key(1035,c.muted,24,"Before refit");
    key(1310,highlight,24,added ? "Added to fit" : "Removed from fit");
    canvas->Modified();
    canvas->Update();
    if (*output) canvas->SaveAs(output);
    return {};
}
}

void DisplayRefitTPC(const char* refitted,Long64_t entry,int track,const char* output="",
                     const char* original="",int cluster=-1)
{
    const auto error=refit_view::DrawPair(refitted,entry,track,output,original,cluster);
    if (!error.empty()) {
        std::cerr<<"DisplayRefitTPC: "<<error<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
