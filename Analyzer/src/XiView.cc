// Loaded by XiEventDisplay.C after the shared TPC viewer.
#include "../include/XiReconstruction.hh"
#include <map>
#include <optional>

namespace xi_view {
using tpc_view::Point;
using tpc_view::Check;
using tpc_view::Graph;
using tpc_view::Text;
using tpc_view::Line;
using tpc_view::Panel;
using tpc_view::width;
using tpc_view::height;
using Vertex = std::optional<Point>;

struct Particle {
    int id=0, pdg=0;
};

struct Decay {
    Vertex primary, xi, lambda;
    Particle parent, neutral, bachelor, baryon, pion;
};

struct Generated {
    Decay side[2]; // Xi-, anti-Xi+
    std::map<int,int> pdg;
};

Generated ReadTruth(TTree& tree,const tpc_view::Event& event)
{
    Generated result;
    if (!tree.GetBranch("G4TrackID")) return result;
    TTreeReader r(&tree);
    TTreeReaderValue<int> eventID(r,"eventID");
    using Ints=TTreeReaderValue<tpc_view::I>;
    using Reals=TTreeReaderValue<tpc_view::D>;
    Ints id(r,"G4TrackID"),parent(r,"G4TrackParentID"),pdg(r,"G4TrackPDG");
    Reals x(r,"G4TrackX"),y(r,"G4TrackY"),z(r,"G4TrackZ");
    TTreeReaderValue<std::vector<std::string>> process(r,"G4TrackCreatorProcess");
    Check(r.SetEntry(event.entry)==TTreeReader::kEntryValid && *eventID==event.id,
          "Cannot read Geant4 truth for this entry");
    auto start=[&](size_t i){return Point{x->at(i),y->at(i),z->at(i)};};
    std::multimap<int,size_t> children;
    for (size_t i=0;i<id->size();++i) {
        result.pdg.emplace(id->at(i),pdg->at(i));
        if (process->at(i)=="Decay") children.emplace(parent->at(i),i);
        if (parent->at(i)==0 && std::abs(pdg->at(i))==3312) {
            auto& d=result.side[pdg->at(i)<0];
            d.parent={id->at(i),pdg->at(i)};
            d.primary=start(i);
        }
    }
    // Geant4 stores production positions. A parent's decay point is the
    // starting position of its decay products, even for neutral daughters.
    for (auto& d : result.side) {
        if (!d.parent.id) continue;
        const int sign=d.parent.pdg>0 ? 1 : -1;
        auto visit=[&](int mother,Vertex& vertex,auto accept) {
            auto range=children.equal_range(mother);
            for (auto it=range.first;it!=range.second;++it) {
                const auto i=it->second;
                vertex=start(i);
                accept(Particle{id->at(i),pdg->at(i)});
            }
        };
        visit(d.parent.id,d.xi,[&](Particle p) {
            if (p.pdg==sign*3122) d.neutral=p;
            if (p.pdg==-sign*211) d.bachelor=p;
        });
        if (d.neutral.id) visit(d.neutral.id,d.lambda,[&](Particle p) {
            if (p.pdg==sign*2212 || p.pdg==sign*2112) d.baryon=p;
            if (p.pdg==-sign*211 || p.pdg==111) d.pion=p;
        });
    }
    return result;
}

struct Candidate {
    int index=-1,pdg=0,truthID=-1,baryon=-1,pion=-1,bachelor=-1;
    Point xi{},lambda{};
    double xiMass=0.,lambdaMass=0.,xiDca=0.,lambdaDca=0.;
    int baryonPID=-1,pionPID=-1,bachelorPID=-1;
    bool Cascade() const { return bachelor>=0; }
};

struct Pair { int minus,plus; double mass; };
enum Group { Pairs, Cascades, Lambdas };
struct Candidates {
    std::vector<Candidate> lambdas,cascades;
    std::vector<Pair> pairs;
    int Count(Group g) const {
        return g==Pairs ? pairs.size() : g==Cascades ? cascades.size() : lambdas.size();
    }
};

// Candidate trees are sparse and keyed by event ID, not by tracking entry.
struct Input {
    std::string tracked;
    bool hasPID=false;
    std::map<int,Candidates> events;
    std::vector<Long64_t> pairEntries;
};

Input Open(const std::string& path,const std::string& overridePath)
{
    namespace fs=std::filesystem;
    TDirectory::TContext ctx;
    TFile file(path.c_str(),"READ");
    auto* source=file.Get<TNamed>("tracked");
    auto* pairs=file.Get<TTree>("pairs");
    Check(source && pairs,"Expected a XiReconstruction output file");
    Input input;
    if (!overridePath.empty()) input.tracked=fs::absolute(overridePath).string();
    if (overridePath.empty()) {
        const fs::path dir=fs::path(path).parent_path(),name=source->GetTitle();
        for (const auto& p : {name,dir/name.filename(),dir/name}) {
            if (fs::is_regular_file(p)) { input.tracked=fs::absolute(p).string(); break; }
        }
    }
    Check(fs::is_regular_file(input.tracked),"Cannot find linked TPCTracking file. Supply its path as argument 4.");
    int event=0;
    for (bool cascade : {false,true}) {
        auto* t=file.Get<TTree>(cascade ? "cascades" : "lambdas");
        Check(t,"Missing candidate tree");
        Candidate a;
        auto bind=[&](const char* key,auto& value) {
            Check(t->SetBranchAddress(key,&value)>=0,std::string("Missing candidate field ")+key);
        };
        bind("eventID",event); bind("index",a.index); bind("pdg",a.pdg); bind("truthID",a.truthID);
        bind("baryonIndex",a.baryon); bind("pionIndex",a.pion);
        if (t->GetBranch("baryonPID")) {
            input.hasPID=true;
            bind("baryonPID",a.baryonPID);
            bind("pionPID",a.pionPID);
            if (cascade) bind("bachelorPID",a.bachelorPID);
        }
        bind("lambdaX",a.lambda.x); bind("lambdaY",a.lambda.y); bind("lambdaZ",a.lambda.z);
        bind("lambdaMass",a.lambdaMass); bind("lambdaDca",a.lambdaDca);
        if (cascade) {
            bind("bachelorIndex",a.bachelor);
            bind("xiX",a.xi.x); bind("xiY",a.xi.y); bind("xiZ",a.xi.z);
            bind("xiMass",a.xiMass); bind("xiDca",a.xiDca);
        }
        for (Long64_t i=0;i<t->GetEntries();++i) {
            Check(t->GetEntry(i)>0,"Cannot read Xi output");
            auto& e=input.events[event];
            auto& rows=cascade ? e.cascades : e.lambdas;
            Check(a.index==int(rows.size()),"Invalid event-local candidate index");
            rows.push_back(a);
        }
        t->ResetBranchAddresses();
    }
    TTreeReader r(pairs);
    TTreeReaderValue<int> id(r,"eventID"),minus(r,"xiIndex"),plus(r,"antiXiIndex");
    TTreeReaderValue<double> mass(r,"mass");
    while (r.Next()) {
        auto& e=input.events[*id];
        Check(e.cascades.at(*minus).pdg==3312 && e.cascades.at(*plus).pdg==-3312,
              "Invalid cascade pair");
        e.pairs.push_back({*minus,*plus,*mass});
    }
    TFile tracked(input.tracked.c_str(),"READ");
    auto* tree=tracked.Get<TTree>("tree");
    Check(tree && tracked.Get<TNamed>("tracking"),"Expected a TPCTracking file");
    TTreeReader entries(tree);
    TTreeReaderValue<int> eventID(entries,"eventID");
    size_t found=0;
    while (entries.Next()) {
        const auto it=input.events.find(*eventID);
        if (it==input.events.end()) continue;
        ++found;
        if (!it->second.pairs.empty()) input.pairEntries.push_back(entries.GetCurrentEntry());
    }
    Check(found==input.events.size(),"Event IDs disagree with the linked TPCTracking file");
    return input;
}

struct State {
    Input input;
    tpc_view::State map;
    Generated truth;
    Group group=Pairs;
    int index=0;
    double half=50.;
    bool gen=true,reco=true;
    const Candidates& Rows() const { return input.events.at(map.event.id); }
    const Candidate* Selected(int side) const {
        const auto& e=Rows();
        if (!e.Count(group)) return nullptr;
        if (group==Pairs) {
            const auto& p=e.pairs.at(index);
            return &e.cascades.at(side ? p.plus : p.minus);
        }
        const auto& c=(group==Cascades ? e.cascades : e.lambdas).at(index);
        return (c.pdg<0)==side ? &c : nullptr;
    }

    void Focus() {
        std::vector<Point> points;
        for (int side : {0,1}) {
            const auto& d=truth.side[side];
            const auto* a=Selected(side);
            if (gen && (!reco || a || !Rows().Count(group))) {
                for (const auto& p : {d.primary,d.xi,d.lambda}) if (p) points.push_back(*p);
            }
            if (reco && a) {
                if (a->Cascade()) points.push_back(a->xi);
                points.push_back(a->lambda);
            }
        }
        if (points.empty()) points.push_back({0.,0.,0.});
        Point lo=points.front(),hi=lo;
        for (auto p : points) {
            lo.x=std::min(lo.x,p.x); hi.x=std::max(hi.x,p.x);
            lo.y=std::min(lo.y,p.y); hi.y=std::max(hi.y,p.y);
        }
        map.x=(lo.x+hi.x)/2.; map.y=(lo.y+hi.y)/2.;
        half=std::max(35.,.7*std::max(hi.x-lo.x,hi.y-lo.y));
    }

    void Load(Long64_t entry) {
        auto next=tpc_view::Load(input.tracked,entry,"");
        TDirectory::TContext ctx;
        TFile file(input.tracked.c_str(),"READ");
        auto* tree=file.Get<TTree>("tree");
        Check(tree,"Missing tracking tree");
        auto& rows=input.events[next.id];
        auto checkFit=[&](int i) {
            Check(i>=0 && size_t(i)<next.tracks.size() && next.tracks[i].status=="Stored fit",
                  "Candidate refers to a missing fit. Check the linked tracking file.");
        };
        for (const auto* list : {&rows.lambdas,&rows.cascades}) for (const auto& a : *list) {
            checkFit(a.baryon);
            checkFit(a.pion);
            if (list==&rows.cascades) checkFit(a.bachelor);
        }
        truth=ReadTruth(*tree,next);
        map.event=std::move(next);
        group=!rows.pairs.empty() ? Pairs : !rows.cascades.empty() ? Cascades : Lambdas;
        index=0;
        Focus();
    }
} view;

struct Ink : tpc_view::Colors {
    int side[2]={TColor::GetColor("#005AAD"),TColor::GetColor("#C43C00")};
};

std::string PID(int pdg)
{
    switch (pdg) {
        case 3312: return "#Xi^{-}"; case -3312: return "#bar{#Xi}^{+}";
        case 3122: return "#Lambda"; case -3122: return "#bar{#Lambda}";
        case 2212: return "p"; case -2212: return "#bar{p}";
        case 2112: return "n"; case -2112: return "#bar{n}";
        case 211: return "#pi^{+}"; case -211: return "#pi^{-}"; case 111: return "#pi^{0}";
        case 11: return "e^{-}"; case -11: return "e^{+}";
        case 13: return "#mu^{-}"; case -13: return "#mu^{+}";
        case 0: return "-";
        default: return std::to_string(pdg);
    }
}

void Mark(const Vertex& p,int color,int style,double size)
{
    if (p) Graph({p->x},{p->y},color,style,size);
}

void Link(const Vertex& a,const Vertex& b,int color,int style)
{
    if (a && b) Graph({a->x,b->x},{a->y,b->y},color,0,2,style);
}

void Overlay(TPad* pad,bool zoom,const Ink& c)
{
    auto& m=view.map;
    tpc_view::Plane(pad,zoom,{},c,m,view.half);
    const double r=zoom ? view.half : lamps_tof::extent;
    const double x=zoom ? m.x : 0.,y=zoom ? m.y : 0.;
    std::vector<Point> labels;
    for (int side : {0,1}) {
        const auto& d=view.truth.side[side];
        const auto* a=view.reco ? view.Selected(side) : nullptr;
        const int color=c.side[side], sign=side ? -1 : 1;
        if (view.gen) {
            Link(d.primary,d.xi,color,2);
            Link(d.xi,d.lambda,color,2);
        }
        if (!a) continue;
        if (a->Cascade()) Link(a->xi,a->lambda,color,1);
        auto daughter=[&](int i,int pdg,Point v) {
            const auto& t=m.event.tracks.at(i);
            const auto& h=t.helix;
            // Project the saved vertex onto the fitted circle. Draw only the
            // extension back to the decay separately from the measured arc.
            const double angle=std::atan2(v.y-h.cy,v.x-h.cx)-h.phi0;
            const double s=h.sense*h.radius*std::remainder(angle,2.*std::acos(-1.));
            auto curve=[&](double start,double end,int style) {
                tpc_view::D u,w;
                for (int k=0;k<=240;++k) {
                    auto p=h.At(start+(end-start)*k/240.);
                    u.push_back(p.x); w.push_back(p.y);
                }
                Graph(u,w,color,0,style==1 ? 3 : 2,style);
            };
            curve(s,t.arc.front(),3);
            curve(t.arc.front(),t.arc.back(),1);
            for (double fraction : {.72,.46,.9,.28,.15,.08}) {
                auto p=h.At(s+(t.arc.back()-s)*fraction);
                if (std::abs(p.x-x)>.82*r || std::abs(p.y-y)>.9*r) continue;
                p.y+=.065*r;
                if (std::any_of(labels.begin(),labels.end(),[&](Point q){
                    return std::abs(p.x-q.x)<.24*r && std::abs(p.y-q.y)<.11*r;
                })) continue;
                labels.push_back(p);
                Text(p.x,p.y,Form("%s  T%d",PID(pdg).c_str(),i),16,color,22,true);
                break;
            }
        };
        daughter(a->baryon,sign*2212,a->lambda);
        daughter(a->pion,-sign*211,a->lambda);
        if (a->Cascade()) daughter(a->bachelor,-sign*211,a->xi);
    }
    for (int side : {0,1}) {
        const auto& d=view.truth.side[side];
        const int color=c.side[side];
        if (view.gen) {
            Mark(d.primary,c.navy,29,1.8);
            Mark(d.xi,color,24,2.3);
            Mark(d.lambda,color,25,2.15);
        }
        if (const auto* a=view.reco ? view.Selected(side) : nullptr) {
            if (a->Cascade()) Mark(a->xi,color,20,1.15);
            Mark(a->lambda,color,21,1.12);
        }
    }
    pad->Modified();
}

std::string XYZ(const Vertex& p)
{
    return p ? Form("%.1f,  %.1f,  %.1f",p->x,p->y,p->z) : "-";
}

void Side(int side,double top,const Ink& c)
{
    const auto& d=view.truth.side[side];
    const auto* a=view.Selected(side);
    const auto& e=view.map.event;
    const int color=c.side[side],sign=side ? -1 : 1;
    const double x=1134;
    auto label=[&](double dx,double dy,std::string s,int ink,bool bold=false,int size=16) {
        Text(x+dx,top-dy,s.c_str(),size,ink,12,bold);
    };
    label(0,0,PID(sign*3312)+"   /   "+PID(sign*3122),color,true,21);
    std::string status="No candidate selected";
    if (a) {
        status=Form("%s index %d",a->Cascade()?"Cascade":"V0",a->index);
        if (!view.truth.pdg.empty()) status+=a->truthID>0 ? "   /   matched" : "   /   unmatched";
    }
    label(115,0,status,color,true,17);
    Line(x,top-20,1578,top-20,c.rule);
    label(0,40,"Vertex",c.muted,true);
    label(81,40,"Generated",c.muted,true);
    label(267,40,"Reconstructed",c.muted,true);
    auto row=[&](int y,int code,const Vertex& gen,const Vertex& fit,int marker) {
        Mark(Point{x+8,top-y,0},color,marker,1.2);
        label(25,y,PID(code),color,true,18);
        label(81,y,XYZ(gen),c.text);
        label(267,y,XYZ(fit),c.text);
    };
    row(70,sign*3312,d.xi,a && a->Cascade() ? Vertex(a->xi) : Vertex{},24);
    row(99,sign*3122,d.lambda,a ? Vertex(a->lambda) : Vertex{},25);
    Line(x,top-118,1578,top-118,c.rule);
    label(0,138,"Daughter",c.muted,true);
    label(85,138,"Gen PID",c.muted,true);
    label(185,138,"Reco PID",c.muted,true);
    label(279,138,"dE/dx",c.muted,true);
    label(351,138,"Owner",c.muted,true);
    auto daughter=[&](int y,const char* role,Particle p,int pdg,int track,int decision) {
        label(0,y,role,c.text);
        label(85,y,p.id ? PID(p.pdg)+"   G"+std::to_string(p.id) : "-",c.text);
        const bool both=decision==int(xi_reco::PID::Ambiguous) || decision==int(xi_reco::PID::Unavailable);
        label(185,y,track>=0 ? PID(pdg)+"  T"+std::to_string(track)+(both?" ?":"") : "-",color,true);
        const double loss=track>=0 ? .01*e.tracks.at(track).dedx : 0.;
        label(279,y,loss>0. && std::isfinite(loss) ? Form("%.2f",loss) : "-",c.text);
        int id=track>=0 && !e.votes.empty() ? e.votes.at(track).clusterID : -1;
        auto it=view.truth.pdg.find(id);
        label(351,y,it==view.truth.pdg.end() ? "-" : PID(it->second)+"   G"+std::to_string(id),
              id>0 && id!=p.id ? c.cluster : c.text);
    };
    daughter(166,"Bachelor",d.bachelor,-sign*211,a ? a->bachelor : -1,a ? a->bachelorPID : -1);
    daughter(194,"Baryon",d.baryon,sign*2212,a ? a->baryon : -1,a ? a->baryonPID : -1);
    daughter(222,"V0 pion",d.pion,-sign*211,a ? a->pion : -1,a ? a->pionPID : -1);
    if (a) {
        std::string mass=Form("%s   %.1f  /  %.2f",PID(sign*3122).c_str(),1000*a->lambdaMass,a->lambdaDca);
        if (a->Cascade()) mass+=Form("       %s   %.1f  /  %.2f",PID(sign*3312).c_str(),1000*a->xiMass,a->xiDca);
        label(0,257,mass,c.text,true);
    } else label(0,257,d.parent.id ? "Generated chain only" : "No generated chain",c.muted);
}

TCanvas* Canvas()
{
    return dynamic_cast<TCanvas*>(gROOT->GetListOfCanvases()->FindObject("lampsXi"));
}

void Build(const Ink& c)
{
    auto* canvas=new TCanvas("lampsXi","LAMPS cascade reconstruction",width,height);
    canvas->SetCanvasSize(width,height);
    canvas->SetFillColor(kWhite);
    Panel(canvas,"xiInfo",0,0,width,height,kWhite);
    Panel(canvas,"xiHeader",0,762,width,68,c.navy);
    for (bool zoom : {false,true}) {
        auto* p=Panel(canvas,zoom?"xiDetail":"xiOverview",zoom?556:4,137,552,552,kWhite);
        p->SetMargin(60./552,14./552,56./552,14./552);
        p->SetTicks(1,1);
        p->AddExec("xiClick","xi_view::Click();");
    }
    if (!canvas->GetAutoExec()) canvas->ToggleAutoExec();
    canvas->cd();
    if (gROOT->IsBatch()) return;
    const char* labels[]={"Raw","Pads","Clusters","Fits","TOF","Gen","Reco","-","+","Focus",
                          "< Event","Event >","Group","< Cand","Cand >","Pair >"};
    for (int i=0;i<16;++i) {
        const double left=436+i*72;
        auto* b=new TButton(labels[i],Form("xi_view::Action(%d)",i),
                            left/width,778./height,(left+67)/width,814./height);
        b->SetFillColor(i==12 || i==15 ? c.highlight : c.light);
        b->SetTextColor(c.navy); b->SetTextSize(.40); b->SetBorderSize(0);
        b->Draw();
    }
}

void Draw()
{
    Ink c;
    c.other=TColor::GetColor("#9285B8");
    if (!Canvas()) Build(c);
    auto* canvas=Canvas();
    auto pad=[&](const char* name){return static_cast<TPad*>(canvas->GetPrimitive(name));};
    const auto& e=view.map.event;
    const auto& rows=view.Rows();
    auto* header=pad("xiHeader");
    header->cd(); header->Clear(); header->Range(0,0,width,68);
    Text(24,34,"LAMPS   /   #Xi",24,kWhite,12,true);
    Text(181,34,Form("Event %d    /    Entry %lld",e.id,e.entry),17,kWhite);
    if (gROOT->IsBatch())
        Text(1574,34,Form("Pairs  %zu     /     Cascades  %zu     /     V0 hypotheses  %zu",
                          rows.pairs.size(),rows.cascades.size(),rows.lambdas.size()),18,kWhite,32);
    auto* info=pad("xiInfo");
    info->cd(); info->Clear(); info->Range(0,0,width,height);
    const int count=rows.Count(view.group);
    const char* groups[]={"Pair","Cascade","V0"};
    Text(35,723,"TPC overview",21,c.text,12,true);
    Text(525,723,Form("%zu tracks    /    %zu clusters",e.tracks.size(),e.cx.size()),16,c.muted,32);
    Text(589,723,"Decay region",21,c.text,12,true);
    std::string title=count ? Form("%s %d of %d",groups[view.group],view.index+1,count) : "No candidates";
    if (view.group==Pairs && count) title+=Form("     M = %.3f GeV/c^{2}",rows.pairs[view.index].mass);
    Text(1095,723,title.c_str(),17,c.text,32,true);
    Line(1117,41,1117,733,c.rule);
    Text(1134,723,"Vertices    /    X, Y, Z  (mm)",20,c.text,12,true);
    auto primary=view.truth.side[0].primary;
    if (!primary) primary=view.truth.side[1].primary;
    Text(1134,688,("Generated primary      "+XYZ(primary)).c_str(),16,c.muted);
    Side(0,643,c); Side(1,338,c);
    Text(1134,36,"Mass (MeV/c^{2})  /  DCA (mm)       dE/dx (keV/cm)",16,c.muted);
    auto legend=[&](int x,int y,int marker,int color,const char* name) {
        Mark(Point{double(x),double(y),0},color,marker,1.4);
        Text(x+20,y,name,16,color,12,true);
    };
    legend(45,108,29,c.navy,"Primary");
    legend(183,108,24,c.navy,"Generated #Xi");
    legend(355,108,25,c.navy,"Generated #Lambda");
    legend(541,108,20,c.navy,"Reco #Xi");
    legend(667,108,21,c.navy,"Reco #Lambda");
    Line(809,108,856,108,c.navy,2,3);
    Text(869,108,"Helix extrapolation",16,c.navy,12,true);
    const char* keys[]={"Raw","Pad hits","Clusters","Other fits"};
    const int inks[]={c.raw,c.pad,c.cluster,c.other};
    for (int i=0;i<4;++i) {
        const bool on=view.map.visible[i];
        const double x=37+149*i;
        if (i<3) Mark(Point{x+7,68,0},inks[i],i==0 ? 20 : i==1 ? 24 : 33,1.1);
        if (i==3) Line(x,68,x+19,68,c.other,2);
        Text(x+25,68,Form("%s%s",keys[i],on?"":" off"),16,on?inks[i]:c.muted);
    }
    if (view.map.visible[4] && e.tof.available) {
        for (int det : {0,1}) {
            const double x=653+det*124;
            lamps_tof::Mark(det,x,68,1.3);
            Text(x+19,68,Form("%sTOF  %d",det?"F":"B",e.tof.count[det]),16,lamps_tof::Color(det));
        }
    } else Text(653,68,view.map.visible[4]?"TOF unavailable":"TOF off",16,c.muted);
    if (!view.gen || !view.reco)
        Text(1094,68,!view.gen && !view.reco ? "Overlays off" : view.gen ? "Generated only" : "Reco only",
             16,c.navy,32,true);
    Text(36,30,"G = Geant4 ID     /     T = track index     /     Owner = cluster vote     /     Pink = different owner",16,c.muted);
    Text(1094,30,view.input.hasPID ? "? = both PID hypotheses allowed" : "Legacy file without dE/dx PID",16,c.muted,32);
    info->Modified();
    Overlay(pad("xiOverview"),false,c);
    Overlay(pad("xiDetail"),true,c);
    canvas->cd(); canvas->Modified(); canvas->Update();
}

void Action(int key)
{
    TVirtualPad::TContext context;
    try {
        const auto& e=view.map.event;
        const int count=view.Rows().Count(view.group);
        if (key>=0 && key<5) view.map.visible[key]=!view.map.visible[key];
        else if (key==5) view.gen=!view.gen;
        else if (key==6) view.reco=!view.reco;
        else if (key==7 || key==8) view.half=std::clamp(view.half*(key==7 ? 1.6 : .625),3.,1000.);
        else if (key==9) view.Focus();
        else if (key==10 || key==11) view.Load((e.entry+e.entries+(key==10 ? -1 : 1))%e.entries);
        else if (key==12 && count) {
            do { view.group=Group((int(view.group)+1)%3); } while (!view.Rows().Count(view.group));
            view.index=0;
            view.Focus();
        } else if ((key==13 || key==14) && count) {
            view.index=(view.index+count+(key==13 ? -1 : 1))%count;
            view.Focus();
        } else if (key==15) {
            const auto& entries=view.input.pairEntries;
            if (entries.empty()) { std::cout<<"No reconstructed pairs in this file.\n"; return; }
            const auto next=std::upper_bound(entries.begin(),entries.end(),e.entry);
            view.Load(next==entries.end() ? entries.front() : *next);
        }
        Draw();
    } catch (const std::exception& ex) { std::cerr<<"XiEventDisplay: "<<ex.what()<<'\n'; }
}

void Click()
{
    if (!gPad || gPad->GetEvent()!=kButton1Up) return;
    const double x=gPad->AbsPixeltoX(gPad->GetEventX()),y=gPad->AbsPixeltoY(gPad->GetEventY());
    if (x<gPad->GetUxmin() || x>gPad->GetUxmax() || y<gPad->GetUymin() || y>gPad->GetUymax()) return;
    TVirtualPad::TContext context;
    view.map.x=x; view.map.y=y;
    Draw();
}
}
