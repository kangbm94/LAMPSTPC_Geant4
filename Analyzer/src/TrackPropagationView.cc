/// @file
/// @brief Interactive, read-only helix extrapolation for the selected EventDisplay track.
#include <fstream>

namespace tpc_view {
bool includeAssigned=false;
Long64_t propagationEntry=-1;
int propagationIndex=-1;
size_t propagationFocus=0;

TCanvas* PropagationCanvas()
{
    return dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsPropagation"));
}

// Use exactly the measured 3D path length and the fitted parameters. Display
// arcs use transverse lengths and may also describe unfitted seeds.
struct Propagation {
    TPCHelixTrack track;
    std::vector<TPCHitPropagator::Match> matches;
    int freeCount=0;
    double extension;

    Propagation(const Event& e,int index,const TPCHitPropagator& search,bool assigned)
        : extension(search.extension)
    {
        Check(index>=0 && size_t(index)<e.tracks.size() && e.tracks[index].fitted,
              "Choose a fitted track in this event");
        const auto& t=e.tracks[index];
        Check(t.length>0. && e.clusterLayer.size()==e.cx.size(),"Missing track length or cluster layers");
        track.fitted=true;
        track.helix_cx=t.helix.cx;
        track.helix_cy=t.helix.cy;
        track.helix_r=t.helix.radius;
        track.phi0=t.helix.phi0;
        track.sense=t.helix.sense;
        track.helix_z0=t.helix.z0;
        track.helix_dz=t.helix.pitch;
        track.length=t.length;
        std::vector<TPCHitCluster> clusters(e.cx.size());
        for (size_t i=0;i<clusters.size();++i) {
            auto& c=clusters[i];
            c.layer=e.clusterLayer[i];
            c.x=e.cx[i]; c.y=e.cy[i]; c.z=e.cz[i];
        }
        matches=search.Find(track,index,clusters,e.owner,assigned);
        for (const auto& m:matches) freeCount+=m.assignedTrack<0;
    }

    std::string Report(const Event& e,int index) const
    {
        std::ostringstream out;
        out<<Form("Event %d / track %d, fitted path 0 to %.2f mm, extension %.1f mm per end\n",
                  e.id,index,track.length,extension)
           <<" cluster layer track    path      predX    predY    predZ     dXY      dZ   score\n";
        for (const auto& m:matches) {
            const auto& p=m.prediction.position;
            out<<Form("%8d%6d%6d%9.2f  %8.2f %8.2f %8.2f %7.2f %7.2f %7.3f\n",
                      m.cluster,e.clusterLayer[m.cluster],m.assignedTrack,m.prediction.path,
                      p.X(),p.Y(),p.Z(),m.residualXY,m.residualZ,m.score);
        }
        out<<freeCount<<" free clusters (track -1), "<<matches.size()-freeCount
           <<" on other tracks. All distances in mm.\n";
        return out.str();
    }
};

void DrawPropagation(const Propagation& result,size_t focus)
{
    const Colors c;
    const int freeColor=TColor::GetColor("#006E55"), takenColor=TColor::GetColor("#AE3C11");
    const auto& hits=result.matches;
    const auto& e=view.event;
    const auto& track=result.track;
    auto* cv=PropagationCanvas();
    if (cv) cv->Clear();
    else cv=new TCanvas("lampsPropagation","LAMPS TPC propagation",width,height);
    cv->SetCanvasSize(width,height);
    cv->SetFillColor(kWhite);
    cv->Range(0,0,width,height);
    auto* header=Panel(cv,"propagationHeader",0,762,width,68,c.navy);
    header->cd();
    header->Range(0,0,width,68);
    Text(26,34,"LAMPS   /   TPC propagation",24,kWhite,12,true);
    Text(480,34,Form("Event %d       /       Track %d",e.id,view.selected),19,kWhite);
    Text(1570,34,Form("%d free      /      %zu on other tracks",result.freeCount,hits.size()-result.freeCount),
         19,kWhite,32);
    cv->cd();
    Text(35,723,"Extrapolated track",22,c.navy,12,true);
    Text(548,723,Form("Extension %.1f mm per end",result.extension),17,c.muted,32);
    Text(598,723,"Pad detail",22,c.navy,12,true);
    Text(1110,723,"100 #times 100 mm",17,c.muted,32);
    Text(1150,723,"Candidate clusters",22,c.navy,12,true);

    // Center the two maps on the candidate without moving the main view.
    State detail;
    detail.event=e;
    detail.selected=view.selected;
    detail.x=view.x; detail.y=view.y;
    if (!hits.empty()) {
        const int id=hits[focus].cluster;
        detail.x=e.cx[id]; detail.y=e.cy[id];
    }
    const auto address=FindLAMPSPad(detail.x,detail.y);
    for (int zoom=0;zoom<2;++zoom) {
        auto* pad=Panel(cv,zoom?"propagationZoom":"propagationEvent",10+562*zoom,137,554,554,kWhite);
        pad->SetMargin(.12,.025,.116,.029);
        pad->SetTicks(1,1);
        Plane(pad,zoom,address,c,detail);
        for (int side:{-1,1}) {
            D x,y;
            for (int j=0;j<=256;++j) {
                const auto p=track.PositionAt((side<0?0.:track.length)+side*result.extension*j/256.);
                x.push_back(p.X()); y.push_back(p.Y());
            }
            Graph(x,y,kBlue+1,0,3,2);
        }
        for (size_t i=0;i<hits.size();++i) {
            const auto& m=hits[i];
            const double x=e.cx[m.cluster],y=e.cy[m.cluster];
            const auto& p=m.prediction.position;
            if (zoom && (std::abs(x-detail.x)>zoomHalf || std::abs(y-detail.y)>zoomHalf)) continue;
            const bool free=m.assignedTrack<0;
            Graph({x},{y},free?freeColor:takenColor,free?24:25,zoom?2.45:1.4);
            if (zoom) Graph({p.X()},{p.Y()},kBlack,5,1.6);
            if (i==focus) Graph({x},{y},kBlack,24,zoom?3.6:2.25);
        }
        pad->Modified();
    }
    cv->cd();
    const int columns[]={1150,1262,1364,1468,1570};
    const char* names[]={"Cluster","Track","dXY","dZ","Score"};
    for (int j=0;j<5;++j) Text(columns[j],667,names[j],17,c.muted,j?32:12,true);
    Line(1150,646,1572,646,c.rule);
    constexpr size_t rows=12;
    const size_t first=focus/rows*rows;
    for (size_t i=first;i<std::min(first+rows,hits.size());++i) {
        const auto& m=hits[i];
        const int y=621-34*int(i-first),ink=m.assignedTrack<0?freeColor:takenColor;
        Text(columns[0],y,Form("%s%d",i==focus?"#rightarrow ":"",m.cluster),17,ink,12,i==focus);
        Text(columns[1],y,m.assignedTrack<0?"free":Form("%d",m.assignedTrack),17,ink,32,i==focus);
        Text(columns[2],y,Form("%.2f",m.residualXY),17,c.text,32,i==focus);
        Text(columns[3],y,Form("%+.2f",m.residualZ),17,c.text,32,i==focus);
        Text(columns[4],y,Form("%.3f",m.score),17,c.text,32,i==focus);
    }
    if (hits.empty()) Text(1150,605,"No compatible clusters",19,c.muted);
    else {
        const auto& m=hits[focus];
        const auto& p=m.prediction.position;
        Line(1150,219,1572,219,c.rule);
        Text(1150,188,Form("Cluster %d     /     Layer %d",m.cluster,e.clusterLayer[m.cluster]),18,c.navy,12,true);
        Text(1570,188,Form("%zu of %zu",focus+1,hits.size()),17,c.muted,32);
        Text(1150,152,Form("Path  %+.2f mm",m.prediction.path),17,c.text);
        Text(1150,116,Form("Predicted XYZ   (%.2f, %.2f, %.2f) mm",p.X(),p.Y(),p.Z()),16,c.text);
    }
    Text(35,109,Form("Fitted path   0 to %.2f mm",track.length),17,c.muted);
    Text(598,109,"Residuals in mm    /    Score #leq 1",17,c.muted);
    Line(30,81,1570,81,c.rule);
    Line(33,42,85,42,kBlue+1,3,2);
    Text(100,42,"Extrapolation",17,kBlue+1);
    auto key=[](double x,int shape,int ink,const char* label) {
        TMarker mark(x,42,shape);
        mark.SetMarkerColor(ink); mark.SetMarkerSize(1.65); mark.DrawClone();
        Text(x+21,42,label,17,ink);
    };
    key(315,24,freeColor,"Free");
    key(453,25,takenColor,"Other track");
    key(664,5,kBlack,"Prediction");
    key(861,24,kBlack,"Selected candidate");
    Text(1570,42,gROOT->IsBatch()?"Ordered by signed path":"Click Propagate again for the next candidate",17,c.muted,32);
    cv->Modified();
    cv->Update();
}

void InspectPropagation(int cluster=-1,const std::string& output="",bool step=false)
{
    const auto& e=view.event;
    const Propagation result(e,view.selected,trialRefit.propagation,includeAssigned);
    const auto& hits=result.matches;
    size_t focus=step && !hits.empty() ? (propagationFocus+1)%hits.size() : 0;
    if (cluster>=0) {
        auto it=std::find_if(hits.begin(),hits.end(),[cluster](const auto& m){return m.cluster==cluster;});
        Check(it!=hits.end(),"Selected cluster is not a propagation candidate for this track");
        focus=it-hits.begin();
    }
    const auto report=result.Report(e,view.selected);
    if (!step) std::cout<<report;
    if (!output.empty()) {
        const auto path=std::filesystem::path(output).replace_extension(".txt");
        if (!(std::ofstream(path)<<report)) throw std::runtime_error("Cannot write "+path.string());
        if (path==output && gROOT->IsBatch()) return;
    }
    DrawPropagation(result,focus);
    propagationEntry=e.entry;
    propagationIndex=view.selected;
    propagationFocus=focus;
    if (!output.empty() && std::filesystem::path(output).extension()!=".txt")
        PropagationCanvas()->SaveAs(output.c_str());
}

void Propagate()
{
    if (!Canvas()) return;
    auto* cv=PropagationCanvas();
    try {
        InspectPropagation(-1,"",cv && propagationEntry==view.event.entry && propagationIndex==view.selected);
    } catch (const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        if (cv) {
            // Returning from an empty event must refresh the previous track.
            propagationEntry=view.event.entry;
            propagationIndex=view.selected;
            propagationFocus=0;
            cv->Clear();
            cv->cd();
            cv->Range(0,0,width,height);
            Text(width/2,height/2,ex.what(),20,kBlack,22);
            cv->Update();
        }
    }
}

void RefreshPropagation()
{
    if (PropagationCanvas() && (propagationEntry!=view.event.entry || propagationIndex!=view.selected))
        Propagate();
}
} // namespace tpc_view
