#include "../src/TPCOwnership.cc"
#include "../src/TPCTOF.cc"
#include "../src/TPCPerformance.cc"
#include "../src/TPCPerformancePlots.cc"
#include "../src/TPCPIDScores.cc"
#include <chrono>

namespace PerformanceChecks {
using namespace tpc_performance;

bool TimeOfFlight()
{
    TPCHelixTrack h;
    h.fitted=true;
    h.sense=-1;
    h.helix_cx=h.helix_r=1000.;
    h.phi0=std::acos(-1.)-.12;
    h.length=350.;
    const double mass=.93827, momentum=.5;
    const double time=720./299.792458*std::hypot(1.,mass/momentum);
    TOFMatcher::Hit barrel{0,4,h.PositionAt(600.),time};
    auto matches=TOFMatcher::Match({h,h},{barrel},7,0.);
    matches[0].Measure(momentum,1,-1);
    matches[1].Measure(momentum,1,1);
    if (!matches[0].status || matches[0].pOverQ!=-momentum ||
        std::abs(matches[0].path-720.)>1e-9 || std::abs(matches[0].mass2-mass*mass)>1e-10 ||
        matches[1].status || !std::isnan(matches[1].mass2)) return false;
    const auto smeared=TOFMatcher::Match({h},{barrel},7,300.)[0];
    if (smeared.time==time || smeared.time!=TOFMatcher::Match({h},{barrel},7,300.)[0].time) return false;
    barrel.position.SetZ(TOFMatcher::matchWindow+1.);
    if (TOFMatcher::Match({h},{barrel},7,0.)[0].index!=-1) return false;

    h.helix_dz=.9;
    const double start=120./std::cos(h.helix_dz);
    h.helix_z0=start*std::sin(h.helix_dz);
    TOFMatcher::Hit forward{1,3,h.PositionAt(800.),.9*(start+800.)/299.792458};
    auto m=TOFMatcher::Match({h},{forward},7,0.)[0];
    m.Measure(1.,2,1);
    return m.status && m.detector==1 && m.pOverQ==.5 && m.beta>1. &&
           std::abs(m.mass2+.19)<1e-10 && m.mass2OverQ2==m.mass2/4.;
}

bool Voting()
{
    // Cluster 0 pools two pads. Track 0 wins two small clusters for ID 7
    // while ID 9 dominates the electron total with one large cluster.
    const auto vote = Vote({0,2,3,4,5,7,8},{7,9,7,7,9,7,9,9},{1,3,4,1,20,2,2,50},
                           {4,4,1,20,4,50},{0,0,1,2,3,4},{0,0,0,0,-1},{4});
    if (vote.cluster.id!=Ints{7,7,9,-1,9} || vote.cluster.votes!=Counts{5,1,20,2,50} ||
        vote.byCluster.id!=Ints{7} || vote.byCluster.votes!=Counts{2} || vote.byCluster.total!=Counts{3} ||
        vote.byElectron.id!=Ints{9} || vote.byElectron.votes!=Counts{25} || vote.byElectron.total!=Counts{33})
        return false;
    const auto tie = Vote({0,1,2},{9,7},{1,3},{1,3},{0,1},{0,0},{2});
    if (tie.byCluster.id!=Ints{-1} || tie.byElectron.id!=Ints{7}) return false;
    // Two clusters owned by 7 on this track, one on a fragment and one unassigned.
    const auto q = Quality({7,7,9,-1,7,7},{0,0,0,0,1,-1},{4,1},{7,7});
    if (q[0].matched!=2 || q[0].available!=4 || q[0].purity!=.5 || q[0].efficiency!=.5 ||
        q[1].purity!=1. || q[1].efficiency!=.25) return false;
    const auto none = Quality({-1,9},{0,1},{1,1},{-1,7});
    if (!std::isnan(none[0].purity) || !std::isnan(none[0].efficiency) ||
        none[1].purity!=0. || !std::isnan(none[1].efficiency)) return false;
    return Vote({0},{},{},{},{},{},{}).byCluster.id.empty();
}

bool Matching()
{
    std::map<int,Primary> primaries;
    primaries[7] = {1,7,211,1.,.599584916,.5};
    primaries[9] = {1,9,-211,-1.,1.,-.5};
    primaries[12] = {1,12,13,-1.,.21,.25};
    primaries[12].parentID = 9;
    primaries[12].primaryID = 9;
    Winners votes;
    for (Votes v : {Votes{{7,5}},Votes{{7,6},{9,1}},Votes{{7,6}},Votes{{9,8}},Votes{{12,6}}})
        votes.Add(v);
    const auto tracks = Match(primaries,votes,{1,1,1,0,1},{5,7,6,8,6},{100.,110.,120.,130.,140.},
          {400.,500.,1000.,600.,700.},{0.,0.,std::acos(.5),0.,0.},-1.);
    const Primary& match = primaries.at(7);
    return tracks.size()==5 && tracks[4].trackID==12 && tracks[4].parentID==9 &&
           tracks[4].primaryID==9 && tracks[4].pdg==13 && std::isfinite(tracks[4].pFit) &&
           tracks[0].recoIndex==0 && tracks[1].recoIndex==1 && !tracks[3].fitted &&
           match.recoIndex==2 && match.nCandidates==3 &&
           match.length==120. && match.nClusters==6 && std::abs(match.deltaPOverP)<1.e-12 &&
           primaries.at(9).recoIndex==-1 && std::isnan(primaries.at(9).pFit) &&
           std::abs(Width68({-1.,0.,1.})-.68)<1.e-12 && std::isnan(Width68({1.}));
}

bool TrackedOnly(const std::filesystem::path& dir,int genfit=0)
{
    // No pad samples or simulation path. Both vote results are already in this tree.
    const auto input = (dir/"tracked.root").string();
    const auto stem = (dir/"tracked_study").string();
    {
        TFile file(input.c_str(),"CREATE");
        TTree tree("tree","TPCTracking");
        int eventID = 3;
        Ints gen{7}, ids{7,9}, parent{0,7}, primary{7,7}, pdg{211,-13}, links{0,0,0}, n{3}, fitted{1};
        std::vector<std::string> methods{"hough"};
        Reals charge{1.,1.}, px{.5,.2}, zero{0.,0.}, length{80.}, radius{700.}, pitch{0.}, loss{180.};
        Reals chi2{2.},xy{1.,0.,0.},z{0.,-1.,0.};
        Ints ndf{1};
        tree.Branch("trackChi2",&chi2);
        tree.Branch("trackNdf",&ndf);
        tree.Branch("clusterPullXY",&xy);
        tree.Branch("clusterPullZ",&z);
        Ints corrected{1};
        Reals kalmanP{.23};
        tree.Branch("trackKalmanStatus",&corrected);
        tree.Branch("trackKalmanP",&kalmanP);
        Ints gfStatus{genfit}, hypothesis{1000020040}, selectedCharge{2};
        if (genfit==-1) {
            // A true unit-charge daughter reconstructed as He4 must keep Z=2
            // even when GenFit fails. The MC charge cannot repair the PID.
            tree.Branch("genfitPdg",&hypothesis);
            tree.Branch("genfitCharge",&selectedCharge);
        }
        Reals gx{.15}, gy{.20}, gz{0.}, gfChi2{2.}, gfNdf{2.};
        if (genfit) {
            tree.Branch("genfitStatus",&gfStatus);
            tree.Branch("genfitPx",&gx);
            tree.Branch("genfitPy",&gy);
            tree.Branch("genfitPz",&gz);
            tree.Branch("genfitChi2",&gfChi2);
            tree.Branch("genfitNdf",&gfNdf);
        }
        tree.Branch("eventID",&eventID);
        tree.Branch("genTrackID",&gen);
        // Include a neutral beam-axis primary and one at rest. Neither
        // belongs in the charged efficiency denominator. Track 9 is a daughter.
        int genN=3;
        Ints genPDG{211,22,2112};
        Reals genPx{.5,0.,0.}, genPy{0.,0.,0.}, genPz{0.,-1.,0.};
        std::string mode="test";
        Long64_t seed=42;
        if (genfit==1) {
            gen={7,12,13};
            ids={7,9,12,13}; parent={0,7,0,0}; primary={7,7,12,13};
            pdg={211,-13,22,2112}; charge={1.,1.,0.,0.};
            px={.5,.2,0.,0.}; zero.resize(4);
            tree.Branch("genMode",&mode);
            tree.Branch("genSeed",&seed);
            tree.Branch("genN",&genN);
            tree.Branch("genPDG",&genPDG);
            tree.Branch("genPx",&genPx);
            tree.Branch("genPy",&genPy);
            tree.Branch("genPz",&genPz);
        }
        tree.Branch("G4TrackID",&ids);
        tree.Branch("G4TrackParentID",&parent);
        tree.Branch("G4TrackPrimaryID",&primary);
        tree.Branch("G4TrackPDG",&pdg);
        tree.Branch("G4TrackCharge",&charge);
        tree.Branch("G4TrackPx",&px);
        tree.Branch("G4TrackPy",&zero);
        tree.Branch("G4TrackPz",&zero);
        tree.Branch("clusterTrack",&links);
        tree.Branch("trackNClusters",&n);
        tree.Branch("trackFitted",&fitted);
        tree.Branch("trackMethod",&methods);
        tree.Branch("trackLength",&length);
        tree.Branch("trackdEdx",&loss);
        tree.Branch("helix_r",&radius);
        tree.Branch("helix_dz",&pitch);
        Ownership votes{{{7,7,9},{1,1,10},{1,1,10}},{{7},{2},{3}},{{9},{10},{12}}};
        votes.Bind(tree);
        tree.Fill();
        tree.Write();
        TNamed("tracking",genfit ? "source=SmearedTPC energyLoss=genfit genfitBz=1" :
                                   "source=SmearedTPC").Write();
    }
    const auto previousDir = std::filesystem::current_path();
    std::filesystem::current_path(dir);
    const auto error = Run(input,"electron",1.,stem);
    std::filesystem::current_path(previousDir);
    if (!error.empty()) return false;
    bool ok = false;
    {
        TFile file((stem+".root").c_str());
        auto* tracks = file.Get<TTree>("tracks");
        auto* primaries = file.Get<TTree>("primaries");
        if (!tracks || file.Get<TH1D>("trackPurity")->Integral()!=1 ||
            file.Get<TH1D>("genfitPValue")->Integral()!=(genfit==1 ? 1 : 0) ||
            bool(file.Get("genfitResolutionCanvas"))!=bool(genfit)) return false;
        if (genfit==1 && tracks->GetEntries("abs(pGenfit-.25)<1e-12 && abs(genfitPValue-exp(-1.))<1e-12")!=1)
            return false;
        if (genfit==-1 && tracks->GetEntries("TMath::IsNaN(pGenfit) && TMath::IsNaN(genfitPValue)")!=1)
            return false;
        // The only matched candidate is a secondary, so it never enters the paired graph.
        if (genfit && file.Get<TParameter<Long64_t>>("genfitPairs")->GetVal()!=0) return false;
        const int nGen=genfit==1 ? 3 : 1;
        const auto* p=file.Get<TH1D>("generatorP");
        const auto* theta=file.Get<TH1D>("generatorTheta");
        auto* generator=file.Get<TCanvas>("generatorCanvas");
        auto* plots=generator ? dynamic_cast<TPad*>(generator->GetPrimitive("plots")) : nullptr;
        auto* panel=plots ? plots->GetPad(1) : nullptr;
        auto* drawn=panel ? dynamic_cast<TH1D*>(panel->GetPrimitive("generatorNTracks")) : nullptr;
        if (!drawn || drawn->GetFillStyle()!=0 || !drawn->FindObject("stats")) return false;
        if (!p || !theta || p->Integral()!=nGen ||
            file.Get<TH1D>("generatorPID")->Integral()!=nGen ||
            file.Get<TH1D>("generatorNTracks")->GetMean()!=nGen ||
            file.Get<TTree>("ownership")->GetEntries(Form("genN==%d",nGen))!=1 ||
            file.Get<TH1D>("generatorPhi")->Integral()!=1 ||
            theta->Integral()!=(genfit==1 ? 2 : 1) ||
            (genfit==1 && (theta->GetBinContent(theta->GetNbinsX())!=1 ||
                            file.Get<TH1D>("generatorCosTheta")->GetBinContent(1)!=1))) return false;
        // A failed GenFit result must fall back to the helix even when the
        // file contains another momentum in the legacy P20 branches.
        const char* selection = genfit==1 ?
            "genfitStatus==1 && trackKalmanStatus==0 && abs(pFit-.25)<1e-12 && abs(deltaPOverP-.25)<1e-12" :
            genfit==-1 ? "genfitStatus==-1 && trackKalmanStatus==0 && pFit==pHelix" :
                         "trackKalmanStatus==1 && abs(pFit-.23)<1e-12 && abs(deltaPOverP-.15)<1e-12";
        ok = tracks && tracks->GetEntries("trackID==9 && parentID==7 && nMatchedClusters==1 && "
              "patternflag==1 && abs(trackPurity-2./3.)<1e-12 && abs(clusterPurity-1./3.)<1e-12")==1 &&
             primaries && primaries->GetEntries("recoIndex==-1 && patternflag==-1 && TMath::IsNaN(trackPurity)")==1 &&
             tracks->GetEntries(selection)==1 &&
             tracks->GetEntries("tofStatus==0 && pidCombinedPdg==0 && TMath::IsNaN(tofMass2)")==1 &&
             tracks->GetEntries("abs(rigidity-.2098547206)<1e-12")==1 &&
             tracks->GetEntries(genfit==-1 ? "genfitPdg==1000020040 && genfitCharge==2 && fitAbsCharge==2 && pHelix==2*rigidity" :
                                             "pHelix==rigidity")==1 &&
             tracks->GetEntries("abs(trackPValue-0.157299207050285)<1e-12 && trackChi2Ndf==2")==1 &&
             file.Get("fitQualityCanvas") && file.Get<TH1D>("clusterPullXY")->GetEntries()==3 &&
             file.Get<TH1D>("clusterPullZ")->GetEntries()==3 &&
             file.Get<TH1D>("trackPValue")->GetEntries()==1 && !file.Get("simulation");
    }
    std::filesystem::remove(input);
    std::filesystem::remove(stem+".root");
    for (auto suffix : {"_generator.png","_efficiency.png","_resolution.png","_dedx.png","_tof_separation.png","_pid_combined.png","_pid_separation.png",
                        "_fit_quality.png","_resolution_pvalue.png","_resolution_genfit.png"}) {
        const auto image = dir/"figs"/(std::string("tracked_study")+suffix);
        if (!genfit && std::string(suffix)=="_resolution_genfit.png") {
            if (std::filesystem::exists(image)) return false;
            continue;
        }
        if (!std::filesystem::is_regular_file(image) || !std::filesystem::file_size(image) ||
            std::filesystem::exists(stem+suffix)) return false;
        std::filesystem::remove(image);
    }
    for (const auto& suffix:PIDScoreFigures()) {
        const auto image=dir/"figs"/(std::string("tracked_study")+suffix);
        if (!std::filesystem::is_regular_file(image)) return false;
        std::filesystem::remove(image);
    }
    std::filesystem::remove(dir/"figs");
    return ok;
}

bool LossCurves(TFile& file)
{
    auto* canvas = file.Get<TCanvas>("dEdxCanvas");
    auto* body = canvas ? dynamic_cast<TPad*>(canvas->GetPrimitive("plots")) : nullptr;
    if (!body) return false;
    // Mean P20 losses in keV/cm at 0.5 GeV/c, and the species-specific panel.
    struct Reference { const char* key; double loss; int panel; };
    for (const auto& ref : {Reference{"dEdxBetheBlochPion",2.345,3},
                            Reference{"dEdxBetheBlochKaon",3.431,0},
                            Reference{"dEdxBetheBlochProton",6.909,4}}) {
        const double expected=ref.panel ? TPCParticleID::Species()[ref.panel-3].ExpectedLoss(.5,TPCGeometryManager::P20)
                                        : .58*ref.loss;
        auto* curve = file.Get<TGraph>(ref.key);
        if (!curve || !std::isfinite(curve->Eval(.5)) || std::abs(curve->Eval(.5)-expected)>.005)
            return false;
        for (int i=1; i<=4; ++i) {
            auto* pad = body->GetPad(i);
            if (!pad || bool(pad->GetPrimitive(ref.key))!=(i<=2 || i==ref.panel)) return false;
        }
    }
    return true;
}

bool IonLossPlot(const std::string& stem)
{
    TDirectory::TContext context;
    std::vector<Primary> rows;
    for (const auto& h:TPCParticleID::Species()) {
        if (!h.IsIon()) continue;
        const int i=rows.size();
        Primary row{0,i,h.absPdg,double(h.z),.505*h.z,0.};
        row.recoIndex=i;
        row.fitAbsCharge=h.z;
        row.pFit=.405*h.z;
        row.dEdx=100.*(5.+i);
        rows.push_back(row);
    }
    // A helium-4 track fitted as singly charged must retain its generated rigidity.
    Primary wrong{0,6,TPCParticleID::alpha,2.,1.01,0.};
    wrong.recoIndex=6;
    wrong.fitAbsCharge=1;
    wrong.pFit=.805;
    wrong.dEdx=1500.;
    rows.push_back(wrong);
    {
        TFile file((stem+".root").c_str(),"CREATE");
        EnergyLoss(rows,{"Rigidity","R","R",10,0.,1.},"",stem,true,.72);
    }
    {
        // Identical input in elementary mode keeps total momentum and omits every ion overlay.
        TFile file((stem+"_elementary.root").c_str(),"CREATE");
        EnergyLoss(rows,{"P","Generated p (GeV/c)","Momentum",10,0.,2.},"",stem+"_elementary",false);
        auto* gen=file.Get<TH2D>("dEdxVsPGen");
        if (file.Get("ionDedxCanvas") || file.Get("dEdxBetheBlochHe4") ||
            !gen || gen->GetBinContent(gen->FindBin(1.01,15.))!=1) return false;
    }
    TFile file((stem+".root").c_str());
    auto* fit=file.Get<TH2D>("dEdxVsPFit");
    auto* gen=file.Get<TH2D>("dEdxVsPGen");
    if (!file.Get("ionDedxCanvas") || !fit || !gen || fit->GetEntries()!=7 ||
        fit->GetBinContent(fit->FindBin(.805,15.))!=1 ||
        gen->GetBinContent(gen->FindBin(.505,15.))!=1) return false;
    int i=0;
    for (auto key:{"Deuteron","Triton","He3","He4","Li6","Li7"}) {
        const auto& h=TPCParticleID::Lookup(rows[i].pdg);
        auto* band=file.Get<TH2D>(Form("dEdxVsPFit%s",key));
        auto* curve=file.Get<TGraph>(Form("dEdxBetheBloch%s",key));
        const double expected=h.ExpectedLoss(.5,TPCGeometryManager::P20,.72);
        if (!band || band->GetBinContent(band->FindBin(.405,5.+i))!=1 ||
            !curve || std::abs(curve->Eval(.5)/expected-1.)>1.e-3) return false;
        ++i;
    }
    return true;
}

bool SpeciesPlot(const std::string& stem)
{
    TDirectory::TContext context;
    std::vector<Primary> rows{{0,11,-211,-1.,.4,.2},{0,12,211,1.,.5,.3}};
    rows[0].recoIndex=0;
    rows[0].pFit=.4;
    rows[0].deltaPOverP=0.;
    rows[0].nClusters=12;
    rows[0].length=240.;
    for (int i=0;i<11;++i) {
        Primary r{0,i,TPCParticleID::alpha,2.,2.,1.};
        if (i<10) {
            r.recoIndex=i+1;
            r.genfitPdg=2212; // PID errors must not change the generated species.
            r.pFit=2.+i*.02;
            r.deltaPOverP=.01*i;
            r.nClusters=30;
            r.length=400.;
        }
        rows.push_back(r);
    }
    {
        TFile file((stem+".root").c_str(),"CREATE");
        SpeciesPlots(rows,stem,"",false);
    }
    TFile file((stem+".root").c_str());
    auto* neg=file.Get<TEfficiency>("species/PiMinus/efficiency");
    auto* pos=file.Get<TEfficiency>("species/PiPlus/efficiency");
    auto* he=file.Get<TEfficiency>("species/He4/efficiency2D");
    auto* graph=file.Get<TGraphAsymmErrors>("species/He4/resolutionVsP");
    auto* summary=file.Get<TGraphAsymmErrors>("resolutionVsSpecies");
    return neg && pos && neg->GetEfficiency(1)==1. && pos->GetEfficiency(1)==0. &&
        he && std::abs(he->GetEfficiency(he->GetGlobalBin(10,10))-10./11.)<1.e-12 &&
        graph && graph->GetN()==1 && std::abs(graph->GetPointY(0)-3.06)<1.e-12 &&
        summary && summary->GetN()==1 && std::abs(summary->GetPointY(0)-3.06)<1.e-12 &&
        file.Get("speciesCanvas") && !file.Get("species/Proton");
}

bool PidPlot(const std::string& stem)
{
    TDirectory::TContext context;
    std::vector<Primary> rows;
    for (int i=0; i<10; ++i) {
        for (int pdg:{i%2 ? -211 : 211,2212}) {
            Primary row{0,i,pdg,1.,.75,0.};
            row.recoIndex=i;
            row.pFit=.525;
            row.pHelix=.825; // PID must use the uncorrected momentum.
            // Equal-sized bands with means 2 and 5, and central half-widths 1 and 2.
            row.dEdx=pdg==2212 ? (i<5 ? 300. : 700.) : (i<5 ? 100. : 300.);
            rows.push_back(row);
            row.pFit=.725;
            if (pdg==2212 && i==9) row.recoIndex=-1; // only nine proton matches
            rows.push_back(row);
            row.recoIndex=i;
            row.pFit=.625;
            row.dEdx=pdg==2212 ? 400. : 180.; // zero spread
            rows.push_back(row);
        }
    }
    {
        TFile file((stem+".root").c_str(),"CREATE");
        EnergyLoss(rows,{"P","p","p",10,0.,1.},"",stem,false);
    }
    TFile file((stem+".root").c_str());
    auto* mean=file.Get<TGraphAsymmErrors>("pidSeparationVsPFit");
    auto* median=file.Get<TGraphAsymmErrors>("pidSeparation68VsPFit");
    auto* counts=file.Get<TH1D>("pidCountsProton");
    auto* pion=file.Get<TGraphAsymmErrors>("pidMedianPion");
    auto* eff=file.Get<TEfficiency>("pidProtonEfficiency");
    auto* mis=file.Get<TEfficiency>("pidPionMisID");
    auto* roc=file.Get<TGraph>("pidROC");
    auto* point=file.Get<TGraph>("pidDefaultPoint");
    if (!eff || !mis || !roc || !point || !roc->GetN() || point->GetN()!=1) return false;
    const int bin=eff->GetTotalHistogram()->FindFixBin(.825);
    if (eff->GetTotalHistogram()->GetBinContent(bin)!=29 ||
        mis->GetTotalHistogram()->GetBinContent(bin)!=30 ||
        std::abs(point->GetPointX(0)-100.*mis->GetEfficiency(bin))>1.e-10 ||
        std::abs(point->GetPointY(0)-100.*eff->GetEfficiency(bin))>1.e-10) return false;
    // Five distinct losses at one momentum. Identical scores must enter together.
    if (roc->GetN()>6 || roc->GetPointX(0)!=0. || roc->GetPointY(0)!=0. ||
        roc->GetPointX(roc->GetN()-1)!=100. || roc->GetPointY(roc->GetN()-1)!=100.) return false;
    bool onCurve=false;
    for (int j=0; j<roc->GetN(); ++j) {
        if (j && (roc->GetPointX(j)<roc->GetPointX(j-1) || roc->GetPointY(j)<roc->GetPointY(j-1))) return false;
        onCurve |= roc->GetPointX(j)==point->GetPointX(0) && roc->GetPointY(j)==point->GetPointY(0);
    }
    if (!onCurve) return false;
    return file.Get("pidSeparationCanvas") && counts && counts->Integral()==29 &&
           pion && pion->GetN()==3 && std::abs(pion->GetPointY(0)-2.)<1.e-12 &&
           mean && median && mean->GetN()==1 && median->GetN()==1 &&
           std::abs(mean->GetPointX(0)-.525)<1.e-12 &&
           std::abs(mean->GetPointY(0)-2.*std::sqrt(.9))<1.e-12 &&
           std::abs(median->GetPointY(0)-2.)<1.e-12;
}

bool CheckScores(const std::string& stem)
{
    TDirectory::TContext context;
    Primary pion{0,7,-211,-1.,.45,.5};
    pion.recoIndex=0;
    pion.rigidity=.426;
    pion.dEdx=142.;
    pion.pidCombinedPdg=-211;
    pion.tof.status=1;
    pion.tof.time=3.1;
    pion.tof.path=800.;
    pion.tof.pOverQ=-.46; // The signed x coordinate must use the initial rigidity.
    std::vector<Primary> rows(20,pion);
    rows.push_back(pion);
    rows.back().tof.status=0;
    rows.push_back(pion);
    rows.back().pdg=211; // Wrong sign. Keep raw scores but omit from the graphs.
    {
        TFile out((stem+".root").c_str(),"CREATE");
        PlotPIDScores(rows,stem,false,true,.58,300.);
    }
    TFile file((stem+".root").c_str());
    auto* tree=file.Get<TTree>("pidScoresByTrack");
    auto* g=file.Get<TGraphAsymmErrors>("pid_combined_PiMinus_pi_pOverQ");
    if (!tree || tree->GetEntries()!=21 || !g || g->GetN()!=1 ||
        std::abs(g->GetPointX(0)+.425)>1.e-12 ||
        file.Get<TParameter<Long64_t>>("pidScorePlotted")->GetVal()!=20) return false;
    TTreeReader reader(tree);
    TTreeReaderValue<Ints> code(reader,"hypothesisPdg");
    TTreeReaderValue<Reals> total(reader,"scoreCombined"),time(reader,"scoreTOF"),loss(reader,"scoreDEdx");
    if (!reader.Next() || *code!=Ints{-211,-2212}) return false;
    for (size_t j=0;j<code->size();++j) {
        const auto& h=TPCParticleID::Lookup(-code->at(j));
        const double expected=h.Score(pion.dEdx,pion.rigidity,.58,{800.,3.1,300.});
        if (total->at(j)!=expected || expected!=time->at(j)+loss->at(j) ||
            loss->at(j)!=h.Score(pion.dEdx,pion.rigidity,.58)) return false;
    }
    return g->GetPointY(0)==total->front();
}

bool Plots(bool withGenfit=true)
{
    TDirectory::TContext context;
    namespace fs = std::filesystem;
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = fs::temp_directory_path()/("tpc-performance-"+std::to_string(stamp));
    if (!fs::create_directory(dir)) return false;
    if (withGenfit && (!TrackedOnly(dir) || !TrackedOnly(dir,1) || !TrackedOnly(dir,-1))) return false;
    const std::string stem = (dir/"test").string();
    bool ok = false;
    {
        TFile file((stem+".root").c_str(),"CREATE");
        std::vector<Primary> rows(11,Primary{0,7,211,1.,1.,1.});
        for (int i=0; i<10; ++i) {
            rows[i].recoIndex = 0;
            rows[i].length = 600.;
            rows[i].nClusters = lamps_pad::nLayers;
            rows[i].deltaPOverP = .01*i;
            rows[i].pFit = 1.+rows[i].deltaPOverP;
            rows[i].fitted=1;
            rows[i].genfitStatus=withGenfit ? 1 : 0;
            rows[i].pGenfit=withGenfit ? rows[i].pFit : missing;
            rows[i].pHelix=withGenfit ? 1.+.02*i : rows[i].pFit;
            rows[i].trackPurity=rows[i].genfitPValue=1.;
            rows[i].pdg = i<6 ? 211 : 2212;
            rows[i].dEdx = i<6 ? 180. : 400.;
            // Exactly 0.01 and an unavailable probability are both excluded.
            rows[i].pValue = i<3 ? .25 : i<8 ? 0. : i==8 ? .01 : missing;
        }
        // These reconstructed tracks have dE/dx but no TOF hits.
        // Reproduce an interactive session where the selected pad differs from gPad.
        TCanvas other("other","other");
        auto* previous = gROOT->GetSelectedPad();
        gROOT->SetSelectedPad(&other);
        Plot(rows,stem,"cluster",1.,0,10,withGenfit);
        gROOT->SetSelectedPad(previous);
    }
    {
        TFile file((stem+".root").c_str());
        auto* joint = file.Get<TEfficiency>("efficiency2D");
        auto* tof = file.Get<TEfficiency>("tofMatchEfficiency");
        if (!file.Get("combinedPidCanvas") || file.Get<TH1D>("pidCombinedFailed")->Integral()!=10 ||
            file.Get<TH2D>("pidCombinedMatched")->GetEntries()!=0) return false;
        if (!tof || tof->GetTotalHistogram()->GetEntries()!=10 ||
            tof->GetPassedHistogram()->Integral()!=0 ||
            file.Get<TParameter<Long64_t>>("tofFailed")->GetVal()!=10) return false;
        auto* width = file.Get<TParameter<double>>("resolution68");
        auto* graph = file.Get<TGraphAsymmErrors>("resolutionVsLength");
        auto* pions = file.Get<TH2D>("dEdxVsPFitPion");
        auto* protons = file.Get<TH2D>("dEdxVsPFitProton");
        auto* generated = file.Get<TH2D>("dEdxVsPGen");
        auto hasGraph = [&](const char* name, int index, const char* key, double expected=missing) {
            auto* canvas = file.Get<TCanvas>(name);
            auto* body = canvas ? dynamic_cast<TPad*>(canvas->GetPrimitive("plots")) : nullptr;
            auto* pad = body ? body->GetPad(index) : nullptr;
            auto* points = pad ? dynamic_cast<TGraphAsymmErrors*>(pad->GetPrimitive(key)) : nullptr;
            return points && points->GetN()==1 &&
                   (!std::isfinite(expected) || std::abs(points->GetPointY(0)-expected)<1.e-12);
        };
        bool resolutionOK = bool(file.Get("genfitResolutionCanvas"))==withGenfit;
        int panel=0;
        for (const char* axis : {"Length","Clusters","P","CosTheta"}) {
            ++panel;
            const std::string key=std::string("resolutionVs")+axis;
            if (withGenfit) {
                for (const char* canvas : {"resolutionCanvas","genfitResolutionCanvas"})
                    resolutionOK &= hasGraph(canvas,panel,(key+"PairedHelix").c_str(),6.12) &&
                                    hasGraph(canvas,panel,(key+"PairedGenfit").c_str(),3.06);
            } else resolutionOK &= hasGraph("resolutionCanvas",panel,key.c_str(),3.06);
        }
        if (withGenfit)
            resolutionOK &= std::abs(file.Get<TParameter<double>>("resolution68PairedGenfit")->GetVal()-.0306)<1.e-12 &&
                            std::abs(file.Get<TParameter<double>>("resolution68PairedHelix")->GetVal()-.0612)<1.e-12 &&
                            file.Get<TH1D>("pairedTrackPurity")->Integral()==10 &&
                            file.Get<TH1D>("pairedGenfitPValue")->Integral()==9 &&
                            file.Get<TH1D>("pairedHelixPValue")->Integral()==9;
        auto* above = file.Get<TParameter<double>>("resolution68PValueAbove");
        auto* below = file.Get<TParameter<double>>("resolution68PValueBelow");
        auto* pid=file.Get<TGraphAsymmErrors>("pidSeparationVsPFit");
        ok = resolutionOK && pid && !pid->GetN() && !file.Get("pidROC") && file.Get("pValueResolutionCanvas") && above && below &&
             std::abs(above->GetVal()-.0068)<1.e-12 && std::abs(below->GetVal()-.0136)<1.e-12 &&
             file.Get<TParameter<Long64_t>>("matchesPValueExcluded")->GetVal()==2 &&
             LossCurves(file) &&
             hasGraph("efficiencyCanvas",1,"efficiencyPointsVsP") &&
             hasGraph("efficiencyCanvas",2,"efficiencyPointsVsCosTheta") &&
             pions && protons && generated && pions->GetEntries()==6 && protons->GetEntries()==4 &&
             generated->GetBinContent(generated->FindBin(.999,1.8))==6 &&
             generated->GetBinContent(generated->FindBin(.999,4.))==4 &&
             joint && width && graph && graph->GetN()==1 &&
             std::abs(joint->GetEfficiency(joint->GetGlobalBin(10,10))-10./11.)<1.e-12 &&
             std::abs(width->GetVal()-.0306)<1.e-12 && std::abs(graph->GetPointY(0)-3.06)<1.e-12;
    }
    if (withGenfit) {
        if (!CheckScores(stem+"_scores")) return false;
        for (const auto& suffix:PIDScoreFigures()) fs::remove(stem+"_scores"+suffix);
        fs::remove(stem+"_scores.root");
        if (!PidPlot(stem+"_bands")) return false;
        for (auto suffix : {".root","_dedx.png","_pid_separation.png"}) fs::remove(stem+"_bands"+suffix);
        if (!IonLossPlot(stem+"_ions")) return false;
        if (!SpeciesPlot(stem+"_split")) return false;
        for (auto species:{"PiMinus","PiPlus","He4"})
            for (auto suffix:{"_efficiency.png","_resolution.png"})
                fs::remove(stem+"_split_"+species+suffix);
        fs::remove(stem+"_split.root");
        fs::remove(stem+"_split_species.png");
        for (auto suffix : {".root","_dedx.png","_dedx_ions.png","_pid_separation.png",
                            "_elementary.root","_elementary_dedx.png","_elementary_pid_separation.png"})
            fs::remove(stem+"_ions"+suffix);
    }
    for (auto suffix : {".root","_efficiency.png","_resolution.png","_dedx.png","_tof_separation.png","_pid_combined.png","_pid_separation.png",
                        "_resolution_pvalue.png","_resolution_genfit.png"}) fs::remove(stem+suffix);
    fs::remove(dir);
    return ok;
}
}

int PerformanceTest()
{
    if (!PerformanceChecks::TimeOfFlight()) return 4;
    if (!PerformanceChecks::Voting()) return 1;
    if (!PerformanceChecks::Matching()) return 2;
    if (!PerformanceChecks::Plots() || !PerformanceChecks::Plots(false)) return 3;
    return 0;
}
