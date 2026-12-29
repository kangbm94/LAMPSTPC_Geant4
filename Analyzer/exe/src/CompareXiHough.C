/// @file
/// @brief Compare the same simulated Xi events tracked with secondary Hough search off and on.
/// Save efficiency plots and tables identifying gained and lost candidates.

#include "../../include/AnalyzerOutput.hh"
// From build/: root -l -b -q 'Analyzer/exe/src/CompareXiHough.C("Out/xi_hough_off.root","Out/xi_tracked.root")'
#include "XiEfficiency.C"
#include <array>

namespace xi_compare {
using namespace xi_eff;

struct Counts {
    int total=0, off=0, on=0, gained=0, lost=0;
    void Add(bool a, bool b) {
        ++total;
        off+=a; on+=b; gained+=!a && b; lost+=a && !b;
    }
    void Write(std::ostream& out,const std::string& group,const std::string& label) const {
        out<<group<<','<<label<<','<<total<<','<<off<<','<<on<<','<<gained<<','<<lost;
        if (total) out<<','<<100.*off/total<<','<<100.*on/total<<','<<100.*(on-off)/total;
        else out<<",,,";
        out<<'\n';
    }
};

struct Sample {
    TFile file;
    TTree* tree;
    std::string config;
    TTreeReader reader;
    Fits fits{reader};
    Truth truth{reader};
    Signals signals{reader};
    std::array<Side,2> sides;
    std::array<int,2> secondaryRoles{};
    int matched=0, unmatched=0;

    explicit Sample(const char* path) : file(path,"READ"), tree(file.Get<TTree>("tree")), reader(tree) {}

    bool Valid(bool secondary) {
        auto* metadata=file.Get<TNamed>("tracking");
        if (!tree || !metadata || !tree->GetBranch("G4TrackID") ||
            !tree->GetBranch("SmearedTPCownerOffset") || !tree->GetBranch("patternflag"))
            return false;
        std::istringstream options(metadata->GetTitle());
        std::string mode;
        signals.minimum=0;
        for (std::string s;options>>s;) {
            if (s.rfind("secondarySearch=",0)==0) mode=s.substr(16);
            else config+=" "+s;
            if (s.rfind("minClusters=",0)==0) signals.minimum=std::stoi(s.substr(12));
        }
        return mode==(secondary ? "secondaryHough" : "off") && signals.minimum>0 &&
               config.find(" source=SmearedTPC ")!=std::string::npos;
    }

    int Read(Long64_t entry,double bz,const Cuts& cuts) {
        if (reader.SetEntry(entry)!=TTreeReader::kEntryValid) return -1;
        const auto tracks=fits.Read();
        const auto result=Reconstruct(tracks,bz,cuts);
        truth.Match(*fits.event,tracks,bz);
        for (int i=0;i<2;++i) sides[i]=Inspect(i ? -1 : 1,truth,signals,tracks,result,bz,cuts);
        // Union of secondary roles over all matched candidates inside the mass window.
        secondaryRoles.fill(0);
        for (const auto& c:result.cascades) {
            if (std::abs(c.xi.M()-xiMass)>cuts.xiWindow || truth.Parent(c)<=0) continue;
            auto& mask=secondaryRoles[c.pdg<0];
            if (truth.flag->at(c.baryon)==2) mask|=1;
            if (truth.flag->at(c.pion)==2) mask|=2;
            if (truth.flag->at(c.bachelor)==2) mask|=4;
        }
        for (const auto& p:result.pairs) {
            if (truth.Parent(result.cascades.at(p.xiIndex))>0 &&
                truth.Parent(result.cascades.at(p.antiXiIndex))>0) ++matched;
            else ++unmatched;
        }
        return std::min(sides[0].stage,sides[1].stage);
    }
};

std::string Roles(int mask)
{
    std::string result;
    if (mask&1) result="Lambda baryon";
    if (mask&2) result+=(result.empty() ? "Lambda pion" : "+Lambda pion");
    if (mask&4) result+=(result.empty() ? "Bachelor pion" : "+Bachelor pion");
    return result;
}

// Secondary search appends tracks. Check the input and primary fits before
// attributing differences to the free-circle search.
bool Paired(Sample& a,Sample& b)
{
    auto& x=a.truth;
    auto& y=b.truth;
    if (*a.fits.event!=*b.fits.event || *x.id!=*y.id || *x.pdg!=*y.pdg || *x.parent!=*y.parent ||
        *x.px!=*y.px || *x.py!=*y.py || *x.pz!=*y.pz || *x.x!=*y.x || *x.y!=*y.y || *x.z!=*y.z ||
        *a.signals.owner!=*b.signals.owner || *a.signals.layer!=*b.signals.layer ||
        x.flag->size()>y.flag->size()) return false;
    for (size_t i=0;i<y.flag->size();++i) {
        if (i>=x.flag->size()) {
            if (y.flag->at(i)!=2) return false;
            continue;
        }
        if ((x.flag->at(i)!=0 && x.flag->at(i)!=1) || x.flag->at(i)!=y.flag->at(i) || x.owner->at(i)!=y.owner->at(i) ||
            a.fits.fitted->at(i)!=b.fits.fitted->at(i)) return false;
        if (!a.fits.fitted->at(i)) continue;
        for (auto field:{&Fits::cx,&Fits::cy,&Fits::radius,&Fits::phi,&Fits::pitch,&Fits::z,&Fits::loss})
            if ((a.fits.*field)->at(i)!=(b.fits.*field)->at(i)) return false;
        if (a.fits.sense->at(i)!=b.fits.sense->at(i)) return false;
    }
    return true;
}

void Table(const std::vector<std::pair<const char*,Counts>>& rows,int minimum)
{
    TLatex text;
    text.SetNDC(); text.SetTextFont(62); text.SetTextSize(.043);
    text.DrawLatex(.03,.93,"#Xi reconstruction with secondary Hough");
    text.SetTextSize(.032);
    text.DrawLatex(.03,.82,"Selection");
    text.SetTextAlign(31);
    text.DrawLatex(.55,.82,"Total");
    text.SetTextColor(kOrange+7); text.DrawLatex(.70,.82,"Off (%)");
    text.SetTextColor(kBlue+1); text.DrawLatex(.85,.82,"On (%)");
    text.SetTextColor(kBlack); text.DrawLatex(.98,.82,"Net");
    text.SetTextFont(42);
    double y=.75;
    for (const auto& [label,c]:rows) {
        text.SetTextAlign(11);
        text.DrawLatex(.03,y,label);
        text.SetTextAlign(31);
        text.DrawLatex(.55,y,Form("%d",c.total));
        if (c.total) {
            text.DrawLatex(.70,y,Form("%.2f",100.*c.off/c.total));
            text.DrawLatex(.85,y,Form("%.2f",100.*c.on/c.total));
            text.DrawLatex(.98,y,Form("%+d",c.on-c.off));
        }
        y-=.069;
    }
    text.SetTextAlign(11); text.SetTextSize(.029);
    text.DrawLatex(.03,.12,"Net counts unique parents, pair events or daughters gained minus lost.");
    text.DrawLatex(.03,.065,Form("Last three rows include daughters with signals on at least %d layers.",minimum));
}

void Plot(const std::vector<const char*>& labels,const std::vector<Counts>& bins,int minimum)
{
    gPad->SetMargin(.13,.04,.23,.17);
    gPad->SetGridy();
    TH1D frame("frame","",bins.size(),0.,bins.size());
    frame.SetDirectory(nullptr);
    frame.SetStats(false);
    double low=100.;
    for (const auto& c:bins)
        if (c.total) low=std::min(low,100.*TEfficiency::Wilson(c.total,std::min(c.on,c.off),.6827,false));
    frame.SetMinimum(std::max(0.,std::floor(low)-1.)); frame.SetMaximum(100.5);
    frame.GetYaxis()->SetTitle("Efficiency (%)");
    frame.GetYaxis()->SetTitleOffset(1.85);
    frame.GetXaxis()->SetTitle("Generated |d_{0}| (mm)");
    frame.GetXaxis()->SetTitleOffset(1.45);
    frame.GetXaxis()->SetLabelSize(.045);
    for (size_t i=0;i<bins.size();++i) frame.GetXaxis()->SetBinLabel(i+1,labels.at(i));
    frame.LabelsOption("h","X");
    frame.DrawCopy("AXIS");
    TLatex text;
    text.SetNDC(); text.SetTextFont(62); text.SetTextSize(.045);
    text.DrawLatex(.13,.93,Form("#Lambda decay p and #bar{p}, at least %d pad layers",minimum));
    text.SetTextAlign(21); text.SetTextFont(42); text.SetTextSize(.029);
    text.DrawLatex(.065,.075,"Total");
    text.DrawLatex(.065,.024,"Net");
    for (size_t i=0;i<bins.size();++i) {
        const double x=.13+.83*(i+.5)/bins.size();
        text.DrawLatex(x,.075,Form("%d",bins[i].total));
        text.DrawLatex(x,.024,Form("%+d",bins[i].on-bins[i].off));
    }
    TLegend key(.13,.835,.95,.915);
    key.SetBorderSize(0); key.SetNColumns(2); key.SetTextSize(.035);
    for (int on:{0,1}) {
        TGraphAsymmErrors graph;
        graph.SetMarkerColor(on ? kBlue+1 : kOrange+7);
        graph.SetLineColor(graph.GetMarkerColor());
        graph.SetMarkerStyle(on ? 20 : 25); graph.SetMarkerSize(1.35);
        for (size_t i=0;i<bins.size();++i) {
            const int n=bins[i].total, k=on ? bins[i].on : bins[i].off;
            if (!n) continue;
            const double p=double(k)/n;
            const int j=graph.GetN();
            graph.SetPoint(j,i+(on ? .59 : .41),100.*p);
            graph.SetPointError(j,0.,0.,100.*(p-TEfficiency::Wilson(n,k,.6827,false)),
                                100.*(TEfficiency::Wilson(n,k,.6827,true)-p));
        }
        if (graph.GetN()) key.AddEntry(graph.DrawClone("P SAME"),on ? "Secondary on" : "Secondary off","pe");
    }
    key.DrawClone();
}

std::string Run(const char* off,const char* on,double bz,const Cuts& cuts={})
{
    TDirectory::TContext context;
    Sample a(off), b(on);
    if (!TPCKalmanReader::FieldMatches(a.file,bz) || !TPCKalmanReader::FieldMatches(b.file,bz))
        return "Field differs from the momentum correction field";
    if (!a.Valid(false) || !b.Valid(true))
        return "Expected electron-mode TrackTPC files in order: secondary off, then on";
    const auto entries=a.tree->GetEntries();
    if (!entries || entries!=b.tree->GetEntries() || a.config!=b.config)
        return "Need equal nonzero event counts and matching primary tracking settings";
    if (!std::isfinite(bz) || bz==0.) return "Invalid field";
    const int minimum=a.signals.minimum;
    Counts parents[Count],pairs[Count],daughter[3],sampled[3],allParents,allPairs,sampledParents,sampledPairs;
    const std::vector<double> edges{5,10,20,40};
    const std::vector<const char*> ranges{"0-5","5-10","10-20","20-40","40+"};
    std::vector<Counts> baryon(ranges.size());
    std::ostringstream changes;
    changes<<"entry,eventID,xiOff,xiOn,antiXiOff,antiXiOn,pairOff,pairOn,xiSecondary,antiXiSecondary\n";
    for (Long64_t entry=0;entry<entries;++entry) {
        const int p=a.Read(entry,bz,cuts), q=b.Read(entry,bz,cuts);
        if (p<0 || q<0 || !Paired(a,b)) return "Unreadable or inconsistent data at entry "+std::to_string(entry);
        allPairs.Add(p==XiWindow,q==XiWindow);
        bool enoughPair=true;
        for (int i=0;i<2;++i) {
            const auto& x=a.sides[i];
            const auto& y=b.sides[i];
            allParents.Add(x.stage==XiWindow,y.stage==XiWindow);
            if (x.stage<Charged) { enoughPair=false; continue; }
            for (int j=Fitted;j<Count;++j) parents[j].Add(x.stage>=j,y.stage>=j);
            bool enough=true;
            for (int h=0;h<3;++h) {
                const int id=x.d[h].id;
                const auto& d=a.truth.daughters.at(id);
                const bool found=d.recoIndex>=0, recovered=b.truth.daughters.at(id).recoIndex>=0;
                daughter[h].Add(found,recovered);
                if (x.d[h].padLayers<minimum) { enough=false; continue; }
                sampled[h].Add(found,recovered);
                if (!h) baryon[std::upper_bound(edges.begin(),edges.end(),d.d0Gen)-edges.begin()].Add(found,recovered);
            }
            if (enough) sampledParents.Add(x.stage==XiWindow,y.stage==XiWindow);
            enoughPair &= enough;
        }
        if (p>=Charged) for (int j=Fitted;j<Count;++j) pairs[j].Add(p>=j,q>=j);
        if (enoughPair) sampledPairs.Add(p==XiWindow,q==XiWindow);
        if (a.sides[0].stage!=b.sides[0].stage || a.sides[1].stage!=b.sides[1].stage)
            changes<<entry<<','<<*a.fits.event<<','<<labels[a.sides[0].stage]<<','<<labels[b.sides[0].stage]
                   <<','<<labels[a.sides[1].stage]<<','<<labels[b.sides[1].stage]<<','<<(p==XiWindow)<<','<<(q==XiWindow)
                   <<','<<Roles(b.secondaryRoles[0])<<','<<Roles(b.secondaryRoles[1])<<'\n';
    }
    std::ostringstream csv;
    csv<<"sample,selection,total,off,on,gained,lost,offPercent,onPercent,deltaPercentagePoints\n";
    allParents.Write(csv,"Generated parents","Xi mass");
    allPairs.Write(csv,"Generated pairs","Xi mass");
    for (int j=Fitted;j<Count;++j) {
        parents[j].Write(csv,"Charged parents",labels[j]);
        pairs[j].Write(csv,"Charged pairs",labels[j]);
    }
    sampledParents.Write(csv,"Sampled parents","Xi mass");
    sampledPairs.Write(csv,"Sampled pairs","Xi mass");
    const char* roles[]={"Lambda baryon","Lambda pion","Bachelor pion"};
    for (int h=0;h<3;++h) {
        daughter[h].Write(csv,"Daughter fit",roles[h]);
        sampled[h].Write(csv,"Sampled daughter fit",roles[h]);
    }
    for (size_t i=0;i<ranges.size();++i) baryon[i].Write(csv,"Sampled baryon fit d0 mm",ranges[i]);
    csv<<"Pair combinations,matched,,"<<a.matched<<','<<b.matched<<",,,,,\n"
       <<"Pair combinations,unmatched,,"<<a.unmatched<<','<<b.unmatched<<",,,,,\n";
    std::cout<<csv.str();
    std::filesystem::create_directories(analyzer::figures);
    const auto stem=analyzer::figures.string()+"/"+std::filesystem::path(on).stem().string()+"_xi_hough";
    if (!(std::ofstream(stem+".csv")<<csv.str()) || !(std::ofstream(stem+"_events.csv")<<changes.str()))
        return "Cannot write comparison CSV";
    TCanvas canvas("xiHough","Secondary Hough comparison",1450,560);
    canvas.Divide(2,1);
    canvas.cd(1);
    Table({{"All generated pairs",allPairs},{"Charged chains, 3 fits",parents[Fitted]},
           {"Charged chains, #Xi mass",parents[XiWindow]},{"Charged pairs, 6 fits",pairs[Fitted]},
           {"Charged pairs, #Xi masses",pairs[XiWindow]},{"#Lambda proton or antiproton",sampled[0]},
           {"#Lambda pion",sampled[1]},{"Bachelor pion",sampled[2]}},minimum);
    canvas.cd(2);
    Plot(ranges,baryon,minimum);
    canvas.SaveAs((stem+".png").c_str());
    return {};
}
}

void CompareXiHough(const char* off="Out/xi_hough_off.root",const char* on="Out/xi_tracked.root",double bz=1.)
{
    const auto error=xi_compare::Run(off,on,bz);
    if (!error.empty()) {
        std::cerr<<"CompareXiHough: "<<error<<std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
