#include "TCanvas.h"
#include "TH1.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TFile.h"
#include "TNamed.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>

namespace tpc_position {
struct Width {
    double in=0.,out=0.,estimate=0.,error=0.;
};

struct Distribution {
    std::vector<double> in,out;
    void Add(double a,double b) { in.push_back(a); out.push_back(b); }
    static double HalfWidth(std::vector<double>& values) {
        std::sort(values.begin(),values.end());
        auto q=[&](double f) {
            const double x=f*(values.size()-1);
            const size_t i=x;
            return values[i]+(x-i)*(values[size_t(std::ceil(x))]-values[i]);
        };
        return .5*(q(.84)-q(.16));
    }
    Width Measure() {
        if (in.size()<2) return {NAN,NAN,NAN,NAN};
        const double a=HalfWidth(in), b=HalfWidth(out);
        return {a,b,std::sqrt(a*b),NAN};
    }
};

// Whole events stay together in each subsample, including split tracks.
struct Sample {
    Distribution all;
    std::array<Distribution,20> groups;
    void Add(Long64_t entry,double a,double b) {
        all.Add(a,b);
        groups[entry%groups.size()].Add(a,b);
    }
    Width Evaluate() {
        Width w=all.Measure();
        double sum=0.,sum2=0.;
        const double n=groups.size();
        for (auto& part:groups) {
            if (part.in.size()<20) return w;
            const auto estimate=part.Measure().estimate;
            sum+=estimate; sum2+=estimate*estimate;
        }
        w.error=std::sqrt(std::max(0.,sum2-sum*sum/n)/(n*(n-1.)));
        return w;
    }
};

struct Bin {
    Sample xy,z;
    void Add(Long64_t entry,double xi,double xo,double zi,double zo) {
        xy.Add(entry,xi,xo);
        z.Add(entry,zi,zo);
    }
    std::array<Width,2> Write(std::ostream& out,const char* group,const char* stage,double lo=0.,double hi=0.) {
        std::array<Width,2> w{xy.Evaluate(),z.Evaluate()};
        if (xy.all.in.empty()) return w;
        out<<group<<','<<stage<<','<<lo<<','<<hi<<','<<xy.all.in.size();
        for (const auto& axis:w) out<<','<<axis.in<<','<<axis.out<<','<<axis.estimate<<','<<axis.error;
        out<<'\n';
        return w;
    }
};

template<size_t N>
void Panel(std::array<Bin,N>& bins,double step,const char* name,const char* axis,
           const char* title,std::ostream& csv)
{
    TGraphErrors graph[2];
    double ymax=.1;
    for (size_t i=0;i<N;++i) {
        auto widths=bins[i].Write(csv,name,"before",i*step,(i+1)*step);
        if (bins[i].xy.all.in.size()<50) continue;
        for (int k:{0,1}) {
            const auto& w=widths[k];
            const double error=std::isfinite(w.error) ? w.error : 0.;
            int point=graph[k].GetN();
            graph[k].SetPoint(point,(i+.5)*step,w.estimate);
            graph[k].SetPointError(point,0.,error);
            ymax=std::max(ymax,w.estimate+error);
        }
    }
    gPad->SetMargin(.14,.055,.16,.20);
    gPad->SetGridy();
    auto* frame=gPad->DrawFrame(0.,0.,step*N,1.17*ymax);
    frame->GetYaxis()->SetTitle("Effective resolution (mm)");
    frame->GetXaxis()->SetTitle(axis);
    for (auto* a:{frame->GetXaxis(),frame->GetYaxis()}) {
        a->CenterTitle(); a->SetTitleSize(.045); a->SetLabelSize(.038);
    }
    frame->GetYaxis()->SetTitleOffset(1.45);
    frame->GetXaxis()->SetTitleOffset(1.28);
    TLatex text;
    text.SetNDC(); text.SetTextSize(.046); text.SetTextFont(62);
    text.DrawLatex(.14,.925,title);
    TLegend key(.14,.818,.94,.90);
    key.SetBorderSize(0); key.SetNColumns(2); key.SetTextSize(.035);
    for (int k:{0,1}) {
        if (!graph[k].GetN()) continue;
        const int color=k==0 ? kBlue+1 : kOrange+7;
        graph[k].SetLineColor(color); graph[k].SetMarkerColor(color);
        graph[k].SetLineWidth(2); graph[k].SetMarkerStyle(k==0 ? 20 : 25); graph[k].SetMarkerSize(1.25);
        key.AddEntry(graph[k].DrawClone("PL SAME"),k ? "Z at XY projection" : "Transverse normal","lp");
    }
    key.DrawClone();
}

// Each cell represents a range in all three variables. Orientations and
// drift are correlated for particles produced at a common target.
struct Cell {
    Bin residuals;
    double incidence=0.,dip=0.,drift=0.,pads=0.,sigmaT=0.,sigmaL=0.;

    void Add(Long64_t entry,double a,double b,double d,int hits,double st,double sl,
             double xi,double xo,double zi,double zo) {
        residuals.Add(entry,xi,xo,zi,zo);
        incidence+=a; dip+=b; drift+=d; pads+=hits; sigmaT+=st*st; sigmaL+=sl*sl;
    }
    size_t Count() const {return residuals.xy.all.in.size();}
    std::array<Width,2> Report(std::ostream& out,const char* group,
                              double a0,double a1,double b0,double b1,double d0,double d1) {
        const double n=Count();
        std::array<Width,2> w{residuals.xy.Evaluate(),residuals.z.Evaluate()};
        if (n) {
            out<<group<<','<<a0<<','<<a1<<','<<b0<<','<<b1<<','<<d0<<','<<d1<<','<<n
               <<','<<incidence/n<<','<<dip/n<<','<<drift/n<<','<<pads/n
               <<','<<std::sqrt(sigmaT/n)<<','<<std::sqrt(sigmaL/n);
            for (auto& axis:w) out<<','<<axis.estimate<<','<<axis.error;
            out<<'\n';
        }
        return w;
    }
};

struct GeometryStudy {
    std::map<std::array<int,3>,Cell> grid;
    std::array<Cell,4> incidence;
    std::array<Cell,8> dip;
    std::array<Cell,7> drift;
    std::array<Cell,12> clouds;

    void Add(Long64_t entry,double a,double b,double d,int hits,double st,double sl,
             double xi,double xo,double zi,double zo) {
        if (!(a>=0. && a<=90. && b>=0. && b<90. && d>=0. && d<1200.)) return;
        auto fill=[&](Cell& c){c.Add(entry,a,b,d,hits,st,sl,xi,xo,zi,zo);};
        fill(grid[{std::min(8,int(a/10)),int(b/10),int(d/100)}]);
        fill(clouds[int(d/100)]);
        if (a<40. && b<10. && d>=100. && d<200.) fill(incidence[int(a/10)]);
        if (a<10. && b<40. && d>=50. && d<250.) fill(dip[int(b/5)]);
        if (a<10. && b>=15. && b<20. && d<350.) fill(drift[int(d/50)]);
    }

    void Draw(int panel,std::ostream& csv) {
        const char* title[]={"Crossing the layer","Dip along Z","Drift at similar track angles","Diffusion model for one electron"};
        const char* selection[]={"Dip < 10#circ, drift 100-200 mm","Incidence < 10#circ, drift 50-250 mm",
                                 "Incidence < 10#circ, dip 15-20#circ","RMS displacement before pad sampling"};
        const char* axis[]={"Transverse incidence #alpha (degrees)","Absolute dip #lambda (degrees)",
                            "Drift distance (mm)","Drift distance (mm)"};
        const double limit[]={40.,40.,350.,1200.};
        const bool model=panel==3;
        TGraphErrors g[2];
        double ymax=.1;
        auto point=[&](Cell& cell,double abscissa,const std::array<Width,2>& w) {
            if (cell.Count()<50) return;
            for (int k:{0,1}) {
                const int j=g[k].GetN();
                const double y=model ? std::sqrt((k ? cell.sigmaL : cell.sigmaT)/cell.Count()) : w[k].estimate;
                const double dy=!model && std::isfinite(w[k].error) ? w[k].error : 0.;
                g[k].SetPoint(j,abscissa,y);
                g[k].SetPointError(j,0.,dy);
                ymax=std::max(ymax,y+dy);
            }
        };
        if (panel==0) for (size_t i=0;i<incidence.size();++i) {
            auto& c=incidence[i];
            if (c.Count()) point(c,c.incidence/c.Count(),c.Report(csv,"incidence",10*i,10*i+10,0,10,100,200));
        }
        if (panel==1) for (size_t i=0;i<dip.size();++i) {
            auto& c=dip[i];
            if (c.Count()) point(c,c.dip/c.Count(),c.Report(csv,"dip",0,10,5*i,5*i+5,50,250));
        }
        if (panel==2) for (size_t i=0;i<drift.size();++i) {
            auto& c=drift[i];
            if (c.Count()) point(c,c.drift/c.Count(),c.Report(csv,"drift",0,10,15,20,50*i,50*i+50));
        }
        if (model) for (size_t i=0;i<clouds.size();++i) {
            auto& c=clouds[i];
            if (c.Count()) point(c,c.drift/c.Count(),c.Report(csv,"allAngles",0,90,0,90,100*i,100*i+100));
        }
        gPad->SetMargin(.135,.055,.155,.26);
        gPad->SetGridy();
        auto* frame=gPad->DrawFrame(0.,0.,limit[panel],1.16*ymax);
        frame->GetYaxis()->SetTitle(model ? "Electron spread (mm)" : "Cluster resolution (mm)");
        frame->GetXaxis()->SetTitle(axis[panel]);
        for (auto* ax:{frame->GetXaxis(),frame->GetYaxis()}) {
            ax->CenterTitle(); ax->SetTitleSize(.044); ax->SetLabelSize(.037);
        }
        frame->GetYaxis()->SetTitleOffset(1.36);
        frame->GetXaxis()->SetTitleOffset(1.24);
        TLatex text;
        text.SetNDC(); text.SetTextFont(62); text.SetTextSize(.05);
        text.DrawLatex(.135,.93,title[panel]);
        text.SetTextFont(42); text.SetTextSize(.039);
        text.DrawLatex(.135,.865,selection[panel]);
        TLegend key(.135,.758,.94,.84);
        key.SetBorderSize(0); key.SetNColumns(2); key.SetTextSize(.037);
        for (int k:{0,1}) {
            if (!g[k].GetN()) continue;
            const int ink=k ? kOrange+7 : kBlue+1;
            g[k].SetLineColor(ink); g[k].SetMarkerColor(ink);
            g[k].SetLineWidth(2); g[k].SetMarkerStyle(k ? 25 : 20); g[k].SetMarkerSize(1.25);
            const char* label=model ? (k ? "Longitudinal" : "Transverse per axis") :
                                      (k ? "Z at XY projection" : "Transverse normal");
            key.AddEntry(g[k].DrawClone("P SAME"),label,"pe");
        }
        if (g[0].GetN()) key.DrawClone();
        else text.DrawLatex(.22,.48,"No bins with 50 or more clusters");
    }

    std::string Save(const std::string& stem) {
        std::ostringstream csv;
        csv<<"sample,incidenceMinDeg,incidenceMaxDeg,dipMinDeg,dipMaxDeg,driftMinMM,driftMaxMM,n,"
              "meanIncidenceDeg,meanDipDeg,meanDriftMM,meanPadHits,electronTMM,electronLMM,"
              "xyEstimateMM,xyStatMM,zEstimateMM,zStatMM\n";
        TCanvas canvas("tpcPositionGeometry","TPC geometry and diffusion",1360,970);
        canvas.Divide(2,2);
        for (int panel=0;panel<4;++panel) {canvas.cd(panel+1); Draw(panel,csv);}
        canvas.SaveAs((stem+"_geometry.png").c_str());
        for (auto& [idx,cell]:grid) {
            if (cell.Count()<50) continue;
            auto [a,b,d]=idx;
            cell.Report(csv,"joint",10*a,10*a+10,10*b,10*b+10,100*d,100*d+100);
        }
        if (!(std::ofstream(stem+"_geometry.csv")<<csv.str())) return "Cannot save geometry table";
        return {};
    }
};

std::string Plot(const std::string& stem)
{
    TDirectory::TContext context;
    TFile f((stem+".root").c_str(),"READ");
    auto* tree=f.Get<TTree>("residuals");
    if (!tree || !f.Get<TNamed>("refitted")) return "Missing residual sample";
    const bool paired=*f.Get<TNamed>("refitted")->GetTitle();
    TTreeReader r(tree);
    TTreeReaderValue<Long64_t> entry(r,"entry");
    TTreeReaderValue<int> flag(r,"patternflag"),changed(r,"changed"),added(r,"added"),n(r,"originalCount");
    TTreeReaderValue<double> drift(r,"driftMM"),angle(r,"absCosTheta"),
        xi(r,"xyIn"),xo(r,"xyOut"),zi(r,"zIn"),zo(r,"zOut"),
        xia(r,"xyInAfter"),xoa(r,"xyOutAfter"),zia(r,"zInAfter"),zoa(r,"zOutAfter");
    TTreeReaderValue<double> incidence(r,"incidenceDeg"),dip(r,"dipDeg"),
        st(r,"electronSigmaTMM"),sl(r,"electronSigmaLMM");
    TTreeReaderValue<int> pads(r,"nPadHits");
    GeometryStudy geometry;
    Bin original,after,modified[2],extra,longTracks,flat,secondary;
    std::array<Bin,12> distance;
    std::array<Bin,10> direction;
    while (r.Next()) {
        auto pre=[&](Bin& b){b.Add(*entry,*xi,*xo,*zi,*zo);};
        auto post=[&](Bin& b){b.Add(*entry,*xia,*xoa,*zia,*zoa);};
        if (*added) {post(extra); continue;}
        pre(original);
        geometry.Add(*entry,*incidence,*dip,*drift,*pads,*st,*sl,*xi,*xo,*zi,*zo);
        if (paired) post(after);
        if (*changed) {pre(modified[0]); post(modified[1]);}
        if (*n>=20) pre(longTracks);
        if (*angle<.2) pre(flat);
        if (*flag==2) pre(secondary);
        if (*drift<1200.) pre(distance.at(size_t(*drift/100.)));
        if (*angle<1.) pre(direction.at(size_t(*angle*10.)));
    }
    std::ostringstream csv;
    csv<<"sample,stage,low,high,n,xyInMM,xyOutMM,xyEstimateMM,xyStatMM,zInMM,zOutMM,zEstimateMM,zStatMM\n";
    original.Write(csv,"original clusters","before");
    after.Write(csv,"original clusters","after");
    modified[0].Write(csv,"changed tracks original clusters","before");
    modified[1].Write(csv,"changed tracks original clusters","after");
    extra.Write(csv,"newly assigned clusters","after");
    longTracks.Write(csv,"at least 20 clusters","before");
    flat.Write(csv,"absCosTheta below 0.2","before");
    secondary.Write(csv,"secondary Hough","before");
    std::cout<<csv.str();
    TCanvas canvas("tpcPosition","TPC single-cluster resolution",1390,550);
    canvas.Divide(2,1);
    canvas.cd(1);
    Panel(distance,100.,"driftMM","Drift distance (mm)","Original clusters by drift distance",csv);
    canvas.cd(2);
    Panel(direction,.1,"absCosTheta","Fitted |cos #theta|","Original clusters by track angle",csv);
    canvas.SaveAs((stem+".png").c_str());
    if (!(std::ofstream(stem+".csv")<<csv.str())) return "Cannot write resolution table";
    return geometry.Save(stem);
}
}
