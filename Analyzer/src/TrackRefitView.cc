/// @file
/// @brief Synchronized cluster-refit zoom for the current EventDisplay selection.
namespace tpc_view {
std::string originalFile;
TPCFinalization trialRefit;

TCanvas* RefitCanvas()
{
    return dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsRefit"));
}

// Live events already contain both stages. With saved tracks, use an explicit
// baseline if available, otherwise replay only this entry through the helix fit.
void RefitStages(Event& a,Event& b)
{
    if (!b.initialOwner.empty()) {
        a.tracks=b.initial;
        a.owner=b.initialOwner;
        return;
    }
    TDirectory::TContext context;
    TFile input(b.file.c_str(),"READ");
    std::filesystem::path baseline=originalFile;
    if (baseline.empty()) {
        if (auto* source=input.Get<TNamed>("beforeRefit")) {
            baseline=source->GetTitle();
            if (!std::filesystem::is_regular_file(baseline))
                baseline=std::filesystem::path(b.file).parent_path()/baseline.filename();
            if (!std::filesystem::is_regular_file(baseline)) baseline.clear();
        }
    }
    if (!baseline.empty()) {
        a=Load(baseline.string(),b.entry,"");
        Check(a.id==b.id && a.cx==b.cx && a.cy==b.cy && a.cz==b.cz &&
              a.tracks.size()==b.tracks.size(),"Different events, clusters or track counts in the two files");
        return;
    }
    auto* config=input.Get<TNamed>("tracking");
    Check(config,"Missing tracking settings for refit");
    std::istringstream options(config->GetTitle());
    TPCAnalysisManager replay;
    replay.clustering=b.policy;
    static_cast<TPCFitOptions&>(replay.fit)=TPCFitOptions::FromMetadata(config->GetTitle());
    replay.finalization.removal.enabled=false;
    for (std::string token;options>>token;) {
        const auto key=token.substr(0,token.find('='));
        const auto value=token.substr(token.find('=')+1);
        auto& o=replay.recognition.options;
        if (key=="methods") replay.recognition=TPCPatternRecognition::Make(value=="following+hough"?"hybrid":value);
        if (key=="secondarySearch") replay.secondarySearch.enabled=value=="secondaryHough";
        if (key=="xyTolerance") o.xyTolerance=std::stod(value);
        if (key=="zTolerance") o.zTolerance=std::stod(value);
        if (key=="maxSeedRms") o.maxSeedRms=std::stod(value);
        if (key=="minClusters") o.minClusters=std::stoi(value);
        if (key=="maxMissingLayers") o.maxMissingLayers=std::stoi(value);
    }
    TPCEvent event;
    for (size_t i=0;i<b.x.size();++i)
        event.hits.push_back({b.sector[i],b.layer[i],b.row[i],b.x[i],b.y[i],b.z[i],b.energy[i],b.charge[i]});
    replay.Reconstruct(event);
    Check(event.hitCluster==b.cluster && event.tracks.size()==b.tracks.size(),
          "Cannot reproduce the original tracking. Supply the original tracked file as second input.");
    for (size_t i=0;i<event.tracks.size();++i)
        Check(event.tracks[i].method==b.tracks[i].method,"Track order differs from the saved event");
    if (input.Get("refit")) {
        DisplayFits(a,event.tracks,a.tracks,a.owner);
    } else {
        Check(event.clusterTrack==a.owner,"Saved baseline differs from the replay");
        trialRefit.Run(event.clusters,event.tracks,replay.fit,replay.recognition.options.minClusters);
        DisplayFits(b,event.tracks,b.tracks,b.owner);
    }
}

// A stored event needs at most one replay as the user visits its tracks.
struct Comparison {
    State before,after;
    explicit Comparison(const Event& event) {
        before.event=after.event=event;
        RefitStages(before.event,after.event);
    }
};
std::unique_ptr<Comparison> comparison;
int refitIndex=-1, refitFocus=-1;
Long64_t refitEntry=-1;

void ResetRefit()
{
    comparison.reset();
    refitEntry=refitIndex=refitFocus=-1;
}

TCanvas* CompareRefit(int focus=-1,bool step=false)
{
    const int index=view.selected;
    Check(index>=0,"No reconstructed track in this event");
    if (!comparison) comparison=std::make_unique<Comparison>(view.event);
    auto& old=comparison->before;
    auto& now=comparison->after;
    const auto& a=old.event;
    const auto& b=now.event;
    I changed,assigned;
    for (size_t i=0;i<b.owner.size();++i) {
        if ((a.owner[i]==index)!=(b.owner[i]==index)) changed.push_back(i);
        if (b.owner[i]==index) assigned.push_back(i);
    }
    const auto& choices=changed.empty() ? assigned : changed;
    Check(!choices.empty(),"No clusters on this track");
    if (step) {
        auto it=std::find(choices.begin(),choices.end(),refitFocus);
        if (it!=choices.end()) focus=choices[(it-choices.begin()+1)%choices.size()];
    }
    if (focus<0) focus=changed.empty() ? assigned[assigned.size()/2] : changed.front();
    Check(size_t(focus)<b.owner.size() && (b.owner[focus]==index || a.owner[focus]==index),
          "Choose a cluster on the selected track before or after the refit");
    refitIndex=index;
    refitEntry=b.entry;
    refitFocus=focus;
    const bool unchanged=a.owner[focus]==b.owner[focus];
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
    Text(905,34,Form("%zu changed",changed.size()),18,c.amber);
    Text(1570,34,Form("Cluster %d     /     Z = %.2f mm",focus,b.cz[focus]),19,kWhite,32);
    const int highlight=unchanged ? c.muted : TColor::GetColor(added ? "#007347" : "#B34124");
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
    key(1310,highlight,24,unchanged ? "Unchanged" : added ? "Added to fit" : "Removed from fit");
    canvas->Modified();
    canvas->Update();
    return canvas;
}

// Repeated clicks step through changed clusters. Main-window navigation
// keeps the comparison synchronized, even when an event has no tracks.
void Refit()
{
    if (!Canvas()) return;
    try {
        CompareRefit(-1,RefitCanvas() && refitIndex==view.selected && refitEntry==view.event.entry);
    } catch (const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        if (auto* canvas=RefitCanvas()) {
            canvas->cd();
            canvas->Clear();
            canvas->Range(0,0,width,height);
            Text(width/2,height/2,ex.what(),20,kBlack,22);
            canvas->Update();
        }
    }
}

void RefreshRefit()
{
    if (RefitCanvas() && (refitIndex!=view.selected || refitEntry!=view.event.entry)) Refit();
}
} // namespace tpc_view
