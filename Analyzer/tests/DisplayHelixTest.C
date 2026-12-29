#include "../include/LoadAnalyzer.hh"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace DisplayHelixChecks {
void Check(bool ok,const char* message)
{
    if (!ok) throw std::runtime_error(message);
}

void CheckSelections()
{
    TTree tree("tree","tracked events");
    int n=0;
    std::vector<int> clusters,electrons;
    tree.Branch("nTracks",&n,"nTracks/I");
    tree.Branch("trackClusterOwnerID",&clusters);
    tree.Branch("trackElectronOwnerID",&electrons);
    tree.Fill();
    n=3;
    clusters={-1,2,-1}; electrons={1,2,3};
    tree.Fill();
    n=1;
    clusters={4}; electrons={5};
    tree.Fill();
    clusters={-1}; electrons={-1};
    tree.Fill();

    tpc_view::Selection s;
    Check(s.Scan(tree,"ambiguous",2).empty() && s.events.size()==2 && s.Current().entry==3,
          "Wrong first matching event");
    Check(s.Step(1).entry==1 && s.Current().tracks==std::vector<int>({0,2}),
          "Forward wrap or track selection failed");
    Check(s.NextTrack(2,1)==0 && s.NextTrack(0,-1)==2 && s.Step(-1).entry==3,
          "Track or event wrap failed");
    Check(s.Scan(tree,"disagree",3).empty() && s.Current().entry==1 && s.Step(1).entry==2,
          "Disagreement filter failed");
    Check(s.Scan(tree,"nTracks>1 && trackElectronOwnerID==3",0).empty() &&
          s.events.size()==1 && s.Current().FirstTrack()==2,"Mixed event and track filter failed");
    Check(s.Scan(tree,"nTracks==0",0).empty() && s.Current().tracks.empty(),"Empty event lost");
    Check(!s.Scan(tree,"nTracks>4",0).empty() && !s.Active(),"Missing no-match error");
    Check(s.Scan(tree,"all",0).empty() && !s.Active(),"Reset failed");
}

void CheckCurve(int sense)
{
    // The sampled arc passes through the +/- pi discontinuity.
    const tpc_view::Helix truth{165.,-70.,420.,sense*3.08,-212.,sense*0.43,sense};
    std::vector<tpc_view::Point> points;
    for (int i=0;i<32;++i) points.push_back(truth.At(i*12.));
    auto fit=truth;
    fit.cx+=12.;
    fit.cy-=26.;
    fit.radius+=35.;
    fit.z0+=7.;
    fit.pitch=0.;
    Check(fit.FitForDisplay(points),"Display fit failed");
    const auto s=fit.Arcs(points);
    Check(fit.sense==sense && std::abs(fit.pitch-truth.pitch)<1.e-6,"Wrong pitch or direction");
    for (std::size_t i=0;i<points.size();++i) {
        const auto p=fit.At(s[i]);
        Check(std::abs(s[i]-i*12.)<1.e-4 && std::hypot(p.x-points[i].x,p.y-points[i].y)<1.e-4
              && std::abs(p.z-points[i].z)<1.e-4,"Incorrect curve");
    }
    const auto seed=fit;
    Check(!fit.FitForDisplay({{1.,0.,1.},{1.,0.,2.},{1.,0.,3.}}),"Accepted degenerate arc");
    Check(seed.cx==fit.cx && seed.radius==fit.radius && seed.pitch==fit.pitch,"Seed changed on failure");
}
}

int DisplayHelixTest()
{
    using namespace DisplayHelixChecks;
    try {
        CheckCurve(1);
        CheckCurve(-1);
        CheckSelections();
    } catch (const std::exception& ex) {
        std::cerr << ex.what() << '\n';
        return 1;
    }
    return 0;
}
