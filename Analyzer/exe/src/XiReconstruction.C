/// @file
/// @brief Build Lambda and Xi decay candidates from fitted tracks using dE/dx and decay geometry.
/// Write candidate and pair trees to a separate ROOT file. MC matching follows reconstruction.

// From build/: root -l -b -q 'Analyzer/exe/src/XiReconstruction.C("Out/xi_tracked.root")'
#ifdef ANALYZER_COMPILED
#include "../../include/XiReconstruction.hh"
#else
#include "../../src/XiReconstruction.cc"
#endif
#include "../../include/TPCKalmanReader.hh"
#include "TDirectory.h"
#include "TEfficiency.h"
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>

namespace xi_reco {
namespace {
using Ints = TTreeReaderValue<std::vector<int>>;
using Reals = TTreeReaderValue<std::vector<double>>;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

struct Fits {
    TTreeReader& r;
    TTreeReaderValue<int> event{r,"eventID"};
    Ints fitted{r,"trackFitted"}, sense{r,"helix_sense"};
    Reals cx{r,"helix_cx"}, cy{r,"helix_cy"}, radius{r,"helix_r"},
          phi{r,"helix_phi0"}, pitch{r,"helix_dz"}, z{r,"helix_z0"}, loss{r,"trackdEdx"};
    TPCKalmanReader kalman{r};
    std::unique_ptr<Reals> length = r.GetTree()->GetBranch("trackLength") ?
        std::make_unique<Reals>(r,"trackLength") : nullptr;

    std::vector<TPCHelixTrack> Read()
    {
        std::vector<TPCHelixTrack> tracks(fitted->size());
        if (loss->size()!=tracks.size()) throw std::runtime_error("Inconsistent trackdEdx vector");
        for (size_t i=0; i<tracks.size(); ++i) {
            if (!fitted->at(i)) continue;
            auto& t = tracks[i];
            t.fitted = true;
            if (kalman.IsGenfit()) t.genfitP=kalman.Momentum(i);
            else {
                t.kalman.status=static_cast<TPCKalmanResult::Status>(kalman.Status(i));
                t.kalman.momentum=kalman.Momentum(i);
            }
            t.dEdx = loss->at(i);
            if (length) t.length = (**length).at(i);
            t.helix_cx = cx->at(i);
            t.helix_cy = cy->at(i);
            t.helix_r = radius->at(i);
            t.phi0 = phi->at(i);
            t.helix_z0 = z->at(i);
            t.helix_dz = pitch->at(i);
            t.sense = sense->at(i);
            if (!(t.helix_r>0.) || !(std::cos(t.helix_dz)>0.) || std::abs(t.sense)!=1 ||
                !std::isfinite(t.PositionAt(0.).Mag2()))
                throw std::runtime_error("Invalid fitted helix");
        }
        return tracks;
    }
};

struct Daughter {
    int eventID, trackID, pdg, parentID, primaryID, parentPDG;
    double x, y, z, pGen, cosTheta;
    int recoIndex=-1, patternflag=-1, nClusters=0, nCandidates=0, chargeFit=0;
    double pFit=missing, deltaPOverP=missing, trackPurity=missing;
    double d0Gen=missing;

    void Bind(TTree& tree)
    {
        tree.Branch("eventID",&eventID);
        tree.Branch("trackID",&trackID);
        tree.Branch("pdg",&pdg);
        tree.Branch("parentID",&parentID);
        tree.Branch("primaryID",&primaryID);
        tree.Branch("parentPDG",&parentPDG);
        tree.Branch("x",&x);
        tree.Branch("y",&y);
        tree.Branch("z",&z);
        tree.Branch("pGen",&pGen);
        tree.Branch("cosTheta",&cosTheta);
        tree.Branch("recoIndex",&recoIndex);
        tree.Branch("patternflag",&patternflag);
        tree.Branch("nClusters",&nClusters);
        tree.Branch("nCandidates",&nCandidates);
        tree.Branch("chargeFit",&chargeFit);
        tree.Branch("pFit",&pFit);
        tree.Branch("deltaPOverP",&deltaPOverP);
        tree.Branch("trackPurity",&trackPurity);
        tree.Branch("d0Gen",&d0Gen);
    }
};

// Truth is consumed only after building the candidates. Keep every charged
// daughter in the efficiency denominator, even if it left zero TPC clusters.
struct Truth {
    TTreeReader& r;
    Ints id{r,"G4TrackID"}, parent{r,"G4TrackParentID"}, pdg{r,"G4TrackPDG"};
    Reals x{r,"G4TrackX"}, y{r,"G4TrackY"}, z{r,"G4TrackZ"},
          px{r,"G4TrackPx"}, py{r,"G4TrackPy"}, pz{r,"G4TrackPz"};
    TTreeReaderValue<std::vector<std::string>> process{r,"G4TrackCreatorProcess"};
    Ints owner{r,"trackClusterOwnerID"}, flag{r,"patternflag"}, count{r,"trackNClusters"};
    TTreeReaderValue<std::vector<long long>> votes{r,"trackClusterOwnerVotes"}, total{r,"trackClusterOwnerTotal"};
    Reals purity{r,"trackClusterPurity"};
    std::map<int,Daughter> daughters;

    void Match(int event, const std::vector<TPCHelixTrack>& tracks, double bz)
    {
        daughters.clear();
        std::map<int,size_t> index;
        for (size_t i=0; i<id->size(); ++i) index.emplace(id->at(i),i);
        for (size_t i=0; i<id->size(); ++i) {
            if (process->at(i)!="Decay" || !index.count(parent->at(i))) continue;
            const size_t mother = index.at(parent->at(i));
            const int code = pdg->at(mother), sign = code>0 ? 1 : -1;
            size_t primary = mother;
            if (code==sign*3312) {
                if (pdg->at(i)!=-sign*211) continue;
            } else if (code==sign*3122) {
                if (process->at(mother)!="Decay" || !index.count(parent->at(mother))) continue;
                primary = index.at(parent->at(mother));
                if (pdg->at(primary)!=sign*3312 ||
                    (pdg->at(i)!=sign*2212 && pdg->at(i)!=-sign*211)) continue;
            } else continue;
            if (parent->at(primary)!=0) continue;
            const double p = std::hypot(px->at(i),py->at(i),pz->at(i));
            daughters.emplace(id->at(i),Daughter{event,id->at(i),pdg->at(i),parent->at(i),
                id->at(primary),code,x->at(i),y->at(i),z->at(i),p,p>0.?pz->at(i)/p:missing});
            // Transverse distance from the beam axis to the production helix.
            // This truth diagnostic is evaluated only after reconstruction.
            const double qb = .000299792458*bz*(pdg->at(i)>0 ? 1. : -1.);
            const double radius = std::hypot(px->at(i),py->at(i))/std::abs(qb);
            const double centre = std::hypot(x->at(i)+py->at(i)/qb,y->at(i)-px->at(i)/qb);
            daughters.at(id->at(i)).d0Gen = std::abs(centre-radius);
        }
        for (int i=0; i<int(tracks.size()); ++i) {
            const auto& track = tracks[i];
            if (!track.fitted) continue;
            auto it = daughters.find(owner->at(i));
            if (it==daughters.end()) continue;
            auto& row = it->second;
            ++row.nCandidates;
            if (!tpc_performance::PreferTrack(i,row.recoIndex,*votes,*total)) continue;
            row.recoIndex = i;
            row.nClusters = count->at(i);
            row.patternflag = flag->at(i);
            row.chargeFit = track.ChargeSign(bz);
            row.trackPurity = purity->at(i);
            row.pFit = track.Momentum(bz);
            if (row.pGen>0.) row.deltaPOverP = (row.pFit-row.pGen)/row.pGen;
        }
    }

    int Parent(const Candidate& candidate)
    {
        const int sign = candidate.pdg>0 ? 1 : -1;
        auto baryon = daughters.find(owner->at(candidate.baryon));
        auto pion = daughters.find(owner->at(candidate.pion));
        if (baryon==daughters.end() || pion==daughters.end()) return -1;
        const auto& a = baryon->second;
        const auto& b = pion->second;
        if (a.pdg!=sign*2212 || b.pdg!=-sign*211 || a.parentID!=b.parentID) return -1;
        if (candidate.bachelor<0) return a.parentID;
        auto bachelor = daughters.find(owner->at(candidate.bachelor));
        if (bachelor==daughters.end() || bachelor->second.pdg!=-sign*211 ||
            bachelor->second.parentID!=a.primaryID) return -1;
        return a.primaryID;
    }
};

struct Row {
    int eventID, index, pdg, baryonIndex, pionIndex, bachelorIndex, lambdaIndex, truthID;
    int baryonPID, pionPID, bachelorPID;
    double lambdaDca, lambdaMass, lambdaX, lambdaY, lambdaZ, baryonPath;
    bool vertexRetry;
    double xiDca, xiMass, xiX, xiY, xiZ, lambdaFlight;
    double px, py, pz;

    void Bind(TTree& t, bool cascade)
    {
        t.Branch("eventID",&eventID);
        t.Branch("index",&index);
        t.Branch("pdg",&pdg);
        t.Branch("baryonIndex",&baryonIndex);
        t.Branch("pionIndex",&pionIndex);
        t.Branch("baryonPID",&baryonPID);
        t.Branch("pionPID",&pionPID);
        t.Branch("truthID",&truthID);
        t.Branch("lambdaDca",&lambdaDca);
        t.Branch("lambdaMass",&lambdaMass);
        t.Branch("lambdaX",&lambdaX);
        t.Branch("lambdaY",&lambdaY);
        t.Branch("lambdaZ",&lambdaZ);
        t.Branch("baryonPath",&baryonPath);
        t.Branch("vertexRetry",&vertexRetry);
        t.Branch("px",&px);
        t.Branch("py",&py);
        t.Branch("pz",&pz);
        if (cascade) {
            t.Branch("lambdaIndex",&lambdaIndex);
            t.Branch("bachelorIndex",&bachelorIndex);
            t.Branch("bachelorPID",&bachelorPID);
            t.Branch("xiDca",&xiDca);
            t.Branch("xiMass",&xiMass);
            t.Branch("xiX",&xiX);
            t.Branch("xiY",&xiY);
            t.Branch("xiZ",&xiZ);
            t.Branch("lambdaFlight",&lambdaFlight);
        }
    }

    void Set(int event, int candidateIndex, const Candidate& c, const std::vector<PID>& pid, int truth)
    {
        eventID = event;
        index = candidateIndex;
        pdg = c.pdg;
        baryonIndex = c.baryon;
        pionIndex = c.pion;
        bachelorIndex = c.bachelor;
        baryonPID = static_cast<int>(pid.at(baryonIndex));
        pionPID = static_cast<int>(pid.at(pionIndex));
        bachelorPID = bachelorIndex<0 ? 0 : static_cast<int>(pid.at(bachelorIndex));
        lambdaIndex = c.lambdaIndex;
        truthID = truth;
        lambdaDca = c.lambdaVertex.dca;
        lambdaMass = c.lambda.M();
        lambdaX = c.lambdaVertex.position.X();
        lambdaY = c.lambdaVertex.position.Y();
        lambdaZ = c.lambdaVertex.position.Z();
        baryonPath = c.lambdaVertex.s;
        vertexRetry = baryonPath>forwardAllowance;
        const auto& p = bachelorIndex<0 ? c.lambda : c.xi;
        px = p.Px();
        py = p.Py();
        pz = p.Pz();
        if (bachelorIndex>=0) {
            xiDca = c.xiVertex.dca;
            xiMass = c.xi.M();
            xiX = c.xiVertex.position.X();
            xiY = c.xiVertex.position.Y();
            xiZ = c.xiVertex.position.Z();
            lambdaFlight = -c.xiVertex.s;
        }
    }
};

void Fill(TTree& tree)
{
    if (tree.Fill()<0) throw std::runtime_error(std::string("Cannot fill ")+tree.GetName());
}

void Analyze(TTree& input, TFile& output, double bz, const Cuts& cuts)
{
    TTreeReader reader(&input);
    Fits fits{reader};
    std::unique_ptr<Truth> truth;
    if (input.GetBranch("G4TrackID")) truth.reset(new Truth{reader});
    output.cd();
    Row row{};
    TTree lambdas("lambdas","Opposite-sign Lambda and anti-Lambda hypotheses");
    TTree cascades("cascades","Xi- and anti-Xi+ candidates");
    row.Bind(lambdas,false);
    row.Bind(cascades,true);

    int eventID, xiIndex, antiXiIndex;
    double pairMass, pairP;
    bool truthMatched;
    TTree pairs("pairs","Disjoint Xi- and anti-Xi+ candidates in the Xi mass window");
    pairs.Branch("eventID",&eventID);
    pairs.Branch("xiIndex",&xiIndex);
    pairs.Branch("antiXiIndex",&antiXiIndex);
    pairs.Branch("mass",&pairMass);
    pairs.Branch("p",&pairP);
    pairs.Branch("truthMatched",&truthMatched);

    Daughter daughter{};
    TTree daughters("daughters","Charged daughters of generated cascades, including misses");
    daughter.Bind(daughters);
    TEfficiency efficiencyP("efficiencyP","Daughter tracking;Production p (GeV/c);Efficiency",30,0.,1.2);
    TEfficiency efficiencyR("efficiencyR","Daughter tracking;Production radius (mm);Efficiency",30,0.,600.);
    efficiencyP.SetDirectory(nullptr);
    efficiencyR.SetDirectory(nullptr);
    TH1D massXi("massXi","Xi^{-};M(p#pi^{-}#pi^{-}) (GeV/c^{2});Candidates",160,1.24,1.56);
    TH1D massAnti("massAntiXi","Anti-Xi^{+};M(#bar{p}#pi^{+}#pi^{+}) (GeV/c^{2});Candidates",160,1.24,1.56);
    TH1D massLambda("massLambda","Both charges;M(p#pi) (GeV/c^{2});Candidates",140,1.07,1.21);
    long long matched = 0, trueCascades = 0;
    for (Long64_t entry=0; entry<input.GetEntries(); ++entry) {
        if (reader.SetEntry(entry)!=TTreeReader::kEntryValid)
            throw std::runtime_error("Failed to read entry "+std::to_string(entry));
        eventID = *fits.event;
        const auto tracks = fits.Read();
        const auto result = Reconstruct(tracks,bz,cuts);
        if (truth) {
            truth->Match(eventID,tracks,bz);
            for (const auto& item : truth->daughters) {
                daughter = item.second;
                const bool found = daughter.recoIndex>=0;
                matched += found;
                efficiencyP.Fill(found,daughter.pGen);
                efficiencyR.Fill(found,std::hypot(daughter.x,daughter.y));
                Fill(daughters);
            }
        }
        for (size_t i=0; i<result.lambdas.size(); ++i) {
            const auto& c = result.lambdas[i];
            row.Set(eventID,i,c,result.pid,truth ? truth->Parent(c) : -1);
            massLambda.Fill(row.lambdaMass);
            Fill(lambdas);
        }
        std::vector<int> labels;
        for (size_t i=0; i<result.cascades.size(); ++i) {
            const auto& c = result.cascades[i];
            row.Set(eventID,i,c,result.pid,truth ? truth->Parent(c) : -1);
            labels.push_back(row.truthID);
            trueCascades += row.truthID>0;
            (row.pdg>0 ? massXi : massAnti).Fill(row.xiMass);
            Fill(cascades);
        }
        for (const auto& pair : result.pairs) {
            xiIndex = pair.xiIndex;
            antiXiIndex = pair.antiXiIndex;
            pairMass = pair.momentum.M();
            pairP = pair.momentum.P();
            truthMatched = labels.at(xiIndex)>0 && labels.at(antiXiIndex)>0;
            Fill(pairs);
        }
    }
    if (truth) {
        efficiencyP.Write();
        efficiencyR.Write();
        std::cout << "Charged daughters with a fitted track: " << matched << "/" << daughters.GetEntries()
                  << "\nTruth-matched cascade candidates: " << trueCascades << '\n';
    }
    TParameter<double>("BzTesla",bz).Write();
    TParameter<double>("maxDcaMM",cuts.maxDca).Write();
    TParameter<double>("lambdaWindowGeV",cuts.lambdaWindow).Write();
    TParameter<double>("xiWindowGeV",cuts.xiWindow).Write();
    TParameter<double>("pidAmbiguity",cuts.pidAmbiguity).Write();
    TParameter<double>("pidScale",cuts.pidScale).Write();
    TParameter<double>("baryonSearchMM",cuts.baryonSearch).Write();
    if (output.Write()<=0 || output.TestBit(TFile::kWriteError))
        throw std::runtime_error("Failed to write reconstruction output");
    std::cout << input.GetEntries() << " events, " << cascades.GetEntries()
              << " cascade candidates, " << pairs.GetEntries() << " pair combinations\n";
}
}

std::string Run(const std::string& tracked, const std::string& output, double bz, const Cuts& cuts)
{
    namespace fs = std::filesystem;
    if (!std::isfinite(bz) || bz==0.) return "Supply a nonzero axial field in tesla";
    if (!std::isfinite(cuts.pidAmbiguity) || cuts.pidAmbiguity<0.)
        return "PID ambiguity tolerance must be finite and nonnegative";
    if (!std::isfinite(cuts.baryonSearch) || cuts.baryonSearch<0.)
        return "Baryon search distance must be finite and nonnegative";
    for (double cut : {cuts.maxDca,cuts.lambdaWindow,cuts.xiWindow,cuts.pidScale})
        if (!std::isfinite(cut) || cut<=0.) return "Cuts must be finite and positive";
    TDirectory::TContext context;
    TFile input(tracked.c_str(),"READ");
    if (!TPCKalmanReader::FieldMatches(input,bz)) return "Field differs from the momentum correction field";
    auto* tree = input.Get<TTree>("tree");
    if (!tree || !input.Get<TNamed>("tracking")) return "Expected TPCTracking output";
    for (auto key : {"eventID","trackFitted","trackdEdx","helix_cx","helix_cy","helix_r","helix_phi0",
                     "helix_z0","helix_dz","helix_sense"})
        if (!tree->GetBranch(key)) return std::string("Missing track branch ")+key;
    if (tree->GetBranch("G4TrackID")) {
        for (auto key : {"G4TrackParentID","G4TrackPDG","G4TrackCreatorProcess","G4TrackX","G4TrackY",
                         "G4TrackZ","G4TrackPx","G4TrackPy","G4TrackPz","trackClusterOwnerID",
                         "trackClusterOwnerVotes","trackClusterOwnerTotal","trackClusterPurity",
                         "trackNClusters","patternflag"})
            if (!tree->GetBranch(key)) return std::string("Missing truth or tracking branch ")+key;
    }
    const fs::path source(tracked);
    const auto name = output.empty() ?
        (source.parent_path()/(source.stem().string()+"_xi.root")).string() : output;
    if (fs::exists(name)) return "Output already exists: "+name;
    TFile file(name.c_str(),"CREATE");
    if (file.IsZombie()) return "Cannot create "+name;
    try {
        TNamed("tracked",tracked.c_str()).Write();
        Analyze(*tree,file,bz,cuts);
        file.Close();
        if (file.TestBit(TFile::kWriteError)) throw std::runtime_error("Cannot close "+name);
    } catch (const std::exception& e) {
        file.Close();
        fs::remove(name);
        return e.what();
    }
    std::cout << "Saved " << name << std::endl;
    return {};
}
}

void XiReconstruction(const char* tracked="Out/xi_tracked.root", const char* output="",
                   double bz=1., double maxDca=10., double lambdaWindow=.015, double xiWindow=.025,
                   double pidAmbiguity=.25, double pidScale=tpc_p20::defaultDEdxScale, double baryonSearch=100.)
{
    const auto error = xi_reco::Run(tracked,output,bz,
        {maxDca,lambdaWindow,xiWindow,pidAmbiguity,pidScale,baryonSearch});
    if (!error.empty()) {
        std::cerr << "XiReconstruction: " << error << std::endl;
        if (gROOT->IsBatch()) gSystem->Exit(1);
    }
}
