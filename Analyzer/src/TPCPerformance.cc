#include "../include/TPCPerformance.hh"
#include "../include/TPCParticleID.hh"
#include "../include/AnalyzerOutput.hh"
#include "../include/TPCKalmanReader.hh"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TMath.h"
#include "Math/DistFunc.h"
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <unordered_map>

namespace tpc_performance {
std::vector<Particle> Match(std::map<int,Particle>& particles, const Winners& winners, const Ints& fitted,
           const Ints& nClusters, const Reals& length, const Reals& radius,
           const Reals& pitch, double bz)
{
    const size_t n = winners.id.size();
    if (fitted.size()!=n || nClusters.size()!=n || radius.size()!=n ||
        pitch.size()!=n || length.size()!=n)
        throw std::runtime_error("Inconsistent fitted track vectors");
    std::vector<Particle> candidates(n);
    for (size_t i=0; i<n; ++i) {
        auto it = particles.find(winners.id[i]);
        auto& candidate = candidates[i];
        if (it!=particles.end()) {
            const auto& p = it->second;
            candidate = {p.eventID,p.trackID,p.pdg,p.charge,p.pGen,p.cosTheta};
            candidate.parentID = p.parentID;
            candidate.primaryID = p.primaryID;
        } else {
            candidate.trackID = winners.id[i];
            candidate.charge = candidate.pGen = candidate.cosTheta = missing;
        }
        candidate.recoIndex = i;
        candidate.fitted = fitted[i];
        candidate.nClusters = nClusters[i];
        candidate.length = length[i];
        if (!fitted[i]) continue;
        // The helix alone measures rigidity. Apply reconstructed charge in SetTrackProperties.
        const double momentum = TPCHelixTrack::Momentum(bz,1.,radius[i],pitch[i]);
        if (!(momentum>0.) || !std::isfinite(momentum) || !(length[i]>0.) || !std::isfinite(length[i]))
            throw std::runtime_error("Invalid fitted helix");
        candidate.pFit = momentum;
        if (it==particles.end()) continue;
        auto& p = it->second;
        if (p.pGen>0.) candidate.deltaPOverP = (momentum-p.pGen)/p.pGen;
        ++p.nCandidates;
        // Keep all candidates. Only the primary efficiency summary needs a single best fit.
        if (!PreferTrack(i,p.recoIndex,winners.votes,winners.total)) continue;
        const int count = p.nCandidates;
        p = candidate;
        p.nCandidates = count;
    }
    return candidates;
}

double Quantile(const Reals& sorted, double fraction)
{
    if (sorted.empty()) return missing;
    const double index = fraction*(sorted.size()-1);
    const size_t lo = index;
    return sorted[lo] + (index-lo)*(sorted[size_t(std::ceil(index))]-sorted[lo]);
}

double Width68(const Reals& sorted)
{
    return sorted.size()<2 ? missing : (Quantile(sorted,.84)-Quantile(sorted,.16))/2;
}

void Particle::Bind(TTree& tree)
{
    tree.Branch("eventID",&eventID);
    tree.Branch("trackID",&trackID);
    tree.Branch("parentID",&parentID);
    tree.Branch("primaryID",&primaryID);
    tree.Branch("fitted",&fitted);
    tree.Branch("trackChi2",&chi2);
    tree.Branch("trackNdf",&ndf);
    tree.Branch("trackChi2Ndf",&chi2Ndf);
    tree.Branch("trackPValue",&pValue);
    tree.Branch("patternflag",&patternflag);
    tree.Branch("trackPurity",&trackPurity);
    tree.Branch("nMatchedClusters",&quality.matched);
    tree.Branch("nTruthClusters",&quality.available);
    tree.Branch("clusterPurity",&quality.purity);
    tree.Branch("clusterEfficiency",&quality.efficiency);
    tree.Branch("pdg",&pdg);
    tree.Branch("charge",&charge);
    tree.Branch("pGen",&pGen);
    tree.Branch("cosTheta",&cosTheta);
    tree.Branch("recoIndex",&recoIndex);
    tree.Branch("nCandidates",&nCandidates);
    tree.Branch("nClusters",&nClusters);
    tree.Branch("length",&length);
    tree.Branch("pFit",&pFit);
    tree.Branch("rigidity",&rigidity);
    tree.Branch("genfitPdg",&genfitPdg);
    tree.Branch("genfitCharge",&genfitCharge);
    tree.Branch("fitAbsCharge",&fitAbsCharge);
    tree.Branch("pHelix",&pHelix);
    tree.Branch("pGenfit",&pGenfit);
    tree.Branch("genfitPValue",&genfitPValue);
    tree.Branch("trackKalmanStatus",&kalmanStatus);
    tree.Branch("genfitStatus",&genfitStatus);
    tree.Branch("deltaPOverP",&deltaPOverP);
    tree.Branch("dEdx",&dEdx);
    tof.Bind(tree);
    tree.Branch("pidDEdxPdg",&pidDEdxPdg);
    tree.Branch("pidCombinedPdg",&pidCombinedPdg);
}

namespace {
using IDs = TTreeReaderValue<Ints>;
using Values = TTreeReaderValue<Reals>;

template<class T>
std::unique_ptr<TTreeReaderValue<T>> OptionalBranch(TTreeReader& reader, const char* name)
{
    if (!reader.GetTree()->GetBranch(name)) return {};
    return std::make_unique<TTreeReaderValue<T>>(reader,name);
}

struct Truth {
    TTreeReader& r;
    IDs generated{r,"genTrackID"}, id{r,"G4TrackID"}, parent{r,"G4TrackParentID"},
        primary{r,"G4TrackPrimaryID"}, pdg{r,"G4TrackPDG"};
    Values charge{r,"G4TrackCharge"}, px{r,"G4TrackPx"}, py{r,"G4TrackPy"}, pz{r,"G4TrackPz"};

    std::unique_ptr<TTreeReaderValue<std::string>> mode=OptionalBranch<std::string>(r,"genMode");
    std::unique_ptr<TTreeReaderValue<Long64_t>> seed=OptionalBranch<Long64_t>(r,"genSeed");
    std::unique_ptr<TTreeReaderValue<int>> genN=OptionalBranch<int>(r,"genN");
    std::unique_ptr<IDs> genPDG=OptionalBranch<Ints>(r,"genPDG");
    std::unique_ptr<Values> genX=OptionalBranch<Reals>(r,"genPx"), genY=OptionalBranch<Reals>(r,"genPy"),
                            genZ=OptionalBranch<Reals>(r,"genPz");

    std::map<int,Particle> Particles(int eventID, const Ints& owners, GeneratorSummary& summary)
    {
        std::unordered_map<int,size_t> index;
        for (size_t i=0; i<id->size(); ++i)
            if (!index.emplace(id->at(i),i).second) throw std::runtime_error("Duplicate G4TrackID");
        std::map<int,Particle> result;
        auto add = [&](int key, bool generatedParticle) {
            const size_t j = index.at(key);
            if (generatedParticle && parent->at(j)!=0) throw std::runtime_error("genTrackID is not a primary");
            const double q = charge->at(j);
            const double p = std::hypot(px->at(j),py->at(j),pz->at(j));
            if (!std::isfinite(q) || !std::isfinite(p)) throw std::runtime_error("Invalid particle");
            if (generatedParticle && (q==0. || p==0.)) return;
            Particle particle{eventID,key,pdg->at(j),q,p,p>0. ? pz->at(j)/p : missing};
            particle.parentID = parent->at(j);
            particle.primaryID = primary->at(j);
            if (!result.emplace(key,particle).second) throw std::runtime_error("Duplicate genTrackID");
        };
        const auto count=generated->size();
        if ((genN && **genN!=int(count)) || (genPDG && (**genPDG).size()!=count) ||
            (genX && (**genX).size()!=count) || (genY && (**genY).size()!=count) ||
            (genZ && (**genZ).size()!=count))
            throw std::runtime_error("Inconsistent generator data for event "+std::to_string(eventID));
        auto record = [&](std::string& label,const std::string& value) {
            if (summary.multiplicity.empty()) label=value;
            else if (label!=value) label="multiple";
        };
        if (mode) record(summary.mode,**mode);
        if (seed) record(summary.seed,std::to_string(**seed));
        summary.multiplicity.push_back(count);
        for (size_t i=0; i<count; ++i) {
            const int key=generated->at(i);
            // Older tracked files have only genTrackID and production records.
            const auto j=index.at(key);
            const int code=genPDG ? (**genPDG)[i] : pdg->at(j);
            if (genX && genY && genZ) summary.Add(code,(**genX)[i],(**genY)[i],(**genZ)[i]);
            else summary.Add(code,px->at(j),py->at(j),pz->at(j));
            add(key,true);
        }
        for (int key : owners)
            if (key>0 && parent->at(index.at(key))>0 && !result.count(key)) add(key,false);
        return result;
    }
};

// Read the outcomes of both votes directly from the tracked tree.
struct SavedVotes {
    IDs id;
    TTreeReaderValue<Counts> votes, total;

    SavedVotes(TTreeReader& r, const std::string& prefix)
        : id(r,(prefix+"ID").c_str()), votes(r,(prefix+"Votes").c_str()),
          total(r,(prefix+"Total").c_str()) {}

    bool Read(Winners& target, size_t count)
    {
        if (id->size()!=count || votes->size()!=count || total->size()!=count) return false;
        target = {*id,*votes,*total};
        return true;
    }
};

struct Reconstruction {
    TTreeReader& r;
    TTreeReaderValue<int> eventID{r,"eventID"};
    IDs clusterTrack{r,"clusterTrack"}, nClusters{r,"trackNClusters"}, fitted{r,"trackFitted"};
    Values length{r,"trackLength"}, radius{r,"helix_r"}, pitch{r,"helix_dz"}, dEdx{r,"trackdEdx"};
    SavedVotes clusters{r,"clusterOwner"}, byCluster{r,"trackClusterOwner"}, byElectron{r,"trackElectronOwner"};
    using Methods = TTreeReaderValue<std::vector<std::string>>;
    TPCKalmanReader kalman{r};
    TOFMatcher tof;
    std::unique_ptr<TPCKalmanReader> diagnosticGenfit;
    std::unique_ptr<Values> genfitChi2, genfitNdf;
    std::unique_ptr<IDs> flags;
    std::unique_ptr<Methods> methods;
    std::unique_ptr<Values> purity, chi2, probability, pullXY, pullZ;
    std::unique_ptr<IDs> ndf;

    Reconstruction(TTreeReader& reader, TTree& tree) : r(reader), tof(reader,tree)
    {
        // Older files may store GenFit as an independent diagnostic. Leave the
        // selected pFit unchanged, but still compare the two measured momenta.
        if (!kalman.IsGenfit() && tree.GetBranch("genfitStatus") && tree.GetBranch("genfitPx") &&
            tree.GetBranch("genfitPy") && tree.GetBranch("genfitPz"))
            diagnosticGenfit=std::make_unique<TPCKalmanReader>(r,true);
        if (HasGenfit() && tree.GetBranch("genfitChi2") && tree.GetBranch("genfitNdf")) {
            genfitChi2=std::make_unique<Values>(r,"genfitChi2");
            genfitNdf=std::make_unique<Values>(r,"genfitNdf");
        }
        if (tree.GetBranch("trackChi2") && tree.GetBranch("trackNdf")) {
            chi2 = std::make_unique<Values>(r,"trackChi2");
            ndf = std::make_unique<IDs>(r,"trackNdf");
            if (tree.GetBranch("trackPValue"))
                probability = std::make_unique<Values>(r,"trackPValue");
        }
        if (tree.GetBranch("clusterPullXY") && tree.GetBranch("clusterPullZ")) {
            pullXY = std::make_unique<Values>(r,"clusterPullXY");
            pullZ = std::make_unique<Values>(r,"clusterPullZ");
        }
        if (tree.GetBranch("patternflag"))
            flags = std::make_unique<IDs>(r,"patternflag");
        else if (tree.GetBranch("trackMethod"))
            methods = std::make_unique<Methods>(r,"trackMethod");
        if (tree.GetBranch("trackClusterPurity"))
            purity = std::make_unique<Values>(r,"trackClusterPurity");
    }

    bool HasGenfit() const { return kalman.IsGenfit() || diagnosticGenfit; }

    bool Consistent(size_t count)
    {
        if (genfitChi2 && ((**genfitChi2).size()!=count || (**genfitNdf).size()!=count)) return false;
        if (pullXY && ((**pullXY).size()!=clusterTrack->size() || (**pullZ).size()!=clusterTrack->size()))
            return false;
        if (chi2 && ((**chi2).size()!=count || (**ndf).size()!=count)) return false;
        if (probability && (**probability).size()!=count) return false;
        return dEdx->size()==count && (!flags || (**flags).size()==count) &&
               (!methods || (**methods).size()==count) && (!purity || (**purity).size()==count);
    }

    void SetTrackProperties(Particle& row, const std::vector<ClusterQuality>& quality,
                            double scale,double sigmaPs,bool ions)
    {
        if (row.recoIndex<0) return;
        const size_t i = row.recoIndex;
        row.dEdx = dEdx->at(i);
        if (!kalman.IsGenfit()) row.kalmanStatus = kalman.Status(i);
        if (HasGenfit()) {
            const auto& gf = diagnosticGenfit ? *diagnosticGenfit : kalman;
            row.genfitStatus=gf.Status(i);
            row.genfitPdg=gf.Pdg(i);
            row.genfitCharge=gf.Charge(i);
            if (row.fitted && row.genfitStatus==1) {
                row.pGenfit=gf.Momentum(i);
                if (genfitChi2) {
                    const double x=(**genfitChi2).at(i), n=(**genfitNdf).at(i);
                    if (std::isfinite(x) && x>=0. && std::isfinite(n) && n>0.)
                        row.genfitPValue=ROOT::Math::chisquared_cdf_c(x,n);
                }
            }
        }
        row.rigidity = row.pFit;
        row.fitAbsCharge = kalman.AbsCharge(i);
        row.pHelix = row.rigidity*row.fitAbsCharge;
        row.pFit = row.fitted && kalman.Status(i)==1 ? kalman.Momentum(i) : row.pHelix;
        row.tof=tof.Result(i,row.pFit,row.fitAbsCharge);
        if (row.rigidity>0. && row.dEdx>0. && std::isfinite(row.dEdx) && std::isfinite(row.tof.pOverQ)) {
            const int sign=row.tof.pOverQ>0. ? 1 : -1;
            auto identify=[&](TPCPIDTiming timing) {
                return sign*TPCParticleID::Candidates(row.dEdx,row.rigidity,sign,0,ions,scale,timing).front().absPdg;
            };
            row.pidDEdxPdg=identify({});
            if (row.tof.status) row.pidCombinedPdg=identify({row.tof.path,row.tof.time,sigmaPs});
        }
        if (row.pGen>0.) row.deltaPOverP = row.pFit/row.pGen-1.;
        if (chi2 && row.fitted) {
            row.chi2 = (**chi2).at(i);
            row.ndf = (**ndf).at(i);
            if (row.ndf>0 && std::isfinite(row.chi2) && row.chi2>=0.) {
                row.chi2Ndf = row.chi2/row.ndf;
                row.pValue = probability ? (**probability).at(i) : TMath::Prob(row.chi2,row.ndf);
            }
        }
        row.quality = quality.at(i);
        if (flags) row.patternflag = (**flags).at(i);
        else if (methods) row.patternflag = TPCHelixTrack::PatternFlag((**methods).at(i));
        if (purity) row.trackPurity = (**purity).at(i);
        else if (byCluster.id->at(i)>0 && row.nClusters>0)
            row.trackPurity = double(byCluster.votes->at(i))/row.nClusters;
    }
};
}

std::string Run(const std::string& tracked, const std::string& policy, double bz,
                const std::string& output, bool ionMode, double dEdxScale, double tofSigmaPs, bool pidIons)
{
    namespace fs = std::filesystem;
    if (!(tofSigmaPs>=0.) || !std::isfinite(tofSigmaPs)) return "Invalid TOF time resolution";
    if (!(dEdxScale>0.) || !std::isfinite(dEdxScale)) return "Invalid dE/dx response scale";
    if (policy!="cluster" && policy!="electron") return "Choose cluster or electron";
    if (!std::isfinite(bz) || bz==0.) return "Supply a nonzero axial field in tesla";
    TDirectory::TContext context;
    TFile reco(tracked.c_str(),"READ");
    auto* recoTree = reco.Get<TTree>("tree");
    if (!TPCKalmanReader::FieldMatches(reco,bz)) return "Field differs from the momentum correction field";
    auto* config = reco.Get<TNamed>("tracking");
    if (!recoTree || !config || std::string(config->GetTitle()).find("source=SmearedTPC")==std::string::npos)
        return "Expected TPCTracking output reconstructed from smeared pads";
    for (auto key : {"eventID","clusterTrack","trackNClusters","trackFitted","trackLength",
                     "trackdEdx","helix_r","helix_dz","genTrackID","G4TrackID","G4TrackParentID",
                     "G4TrackPrimaryID","G4TrackPDG","G4TrackCharge","G4TrackPx","G4TrackPy","G4TrackPz",
                     "clusterOwnerID","clusterOwnerVotes","clusterOwnerTotal",
                     "trackClusterOwnerID","trackClusterOwnerVotes","trackClusterOwnerTotal",
                     "trackElectronOwnerID","trackElectronOwnerVotes","trackElectronOwnerTotal"}) {
        if (!recoTree->GetBranch(key))
            return std::string("Tracked file is missing ")+key+
                   ". Use a TPCTracking file with embedded electron-mode truth and ownership.";
    }
    TTreeReader reader(recoTree);
    Truth g4{reader};
    Reconstruction fit{reader,*recoTree};
    const fs::path path(tracked);
    const auto stem = output.empty() ?
        (path.parent_path()/(path.stem().string()+"_"+policy+(ionMode ? "_ion_performance" : "_performance"))).string() : output;
    if (fs::exists(stem+".root")) return "Output already exists: "+stem+".root";
    const auto& figures = analyzer::figures;
    const auto figureStem = (figures/fs::path(stem).filename()).string();
    std::error_code ec;
    fs::create_directories(figures,ec);
    if (ec) return "Cannot create "+figures.string()+": "+ec.message();
    std::vector<std::string> figureSuffixes = {"_generator.png","_efficiency.png","_resolution.png","_dedx.png",
                                             "_pid_combined.png","_tof_separation.png","_pid_separation.png","_fit_quality.png","_resolution_pvalue.png"};
    for (const auto& suffix:PIDScoreFigures()) figureSuffixes.push_back(suffix);
    if (fit.HasGenfit()) figureSuffixes.push_back("_resolution_genfit.png");
    for (const auto& suffix : figureSuffixes)
        if (fs::exists(figureStem+suffix)) return "Output already exists: "+figureStem+suffix;

    TFile file((stem+".root").c_str(),"CREATE");
    if (file.IsZombie()) return "Cannot create performance file";
    // Cling may abort the session on a thrown exception. Return input errors
    // after local trees go out of scope so an incomplete file can be discarded.
    auto process = [&]() -> std::string {
        int eventID = -1;
        Ownership votes;
        Primary row{};
        GeneratorSummary generator;
        FitQuality diagnostics;
        TTree owners("ownership","Per-event votes in TPCTracking index order");
        owners.Branch("eventID",&eventID);
        int genN = 0;
        owners.Branch("genN",&genN);
        votes.Bind(owners);
        TTree particles("primaries","Charged generated primaries including misses");
        row.Bind(particles);
        TTree recoTracks("tracks","Every reconstructed track including secondaries and split candidates");
        row.Bind(recoTracks);
        std::vector<Primary> rows;
        long long different = 0, tracks = 0;
        for (Long64_t entry=0; entry<recoTree->GetEntries(); ++entry) {
            if (reader.SetEntry(entry)!=TTreeReader::kEntryValid)
                return "Cannot read tracked entry "+std::to_string(entry);
            eventID = *fit.eventID;
            if (!fit.clusters.Read(votes.cluster,fit.clusterTrack->size()) ||
                !fit.byCluster.Read(votes.byCluster,fit.nClusters->size()) ||
                !fit.byElectron.Read(votes.byElectron,fit.nClusters->size()))
                return "Inconsistent saved votes at entry "+std::to_string(entry);
            for (size_t i=0; i<votes.byCluster.id.size(); ++i) {
                ++tracks;
                different += votes.byCluster.id[i]!=votes.byElectron.id[i];
            }
            const auto& winners = policy=="cluster" ? votes.byCluster : votes.byElectron;
            auto truthRows = g4.Particles(eventID,winners.id,generator);
            genN=generator.multiplicity.back();
            if (owners.Fill()<0) throw std::runtime_error("Failed to write votes");
            const auto quality = Quality(votes.cluster.id,*fit.clusterTrack,*fit.nClusters,winners.id);
            const auto candidates = Match(truthRows,winners,*fit.fitted,*fit.nClusters,*fit.length,
                                          *fit.radius,*fit.pitch,bz);
            if (!fit.Consistent(candidates.size()))
                return "Inconsistent track properties at entry "+std::to_string(entry);
            fit.tof.Read(eventID,tofSigmaPs,bz,*fit.fitted,*fit.radius,*fit.pitch,*fit.length);
            if (fit.pullXY) {
                for (double x : **fit.pullXY) if (std::isfinite(x)) diagnostics.xy.Fill(x);
                for (double z : **fit.pullZ) if (std::isfinite(z)) diagnostics.z.Fill(z);
            }
            for (size_t i=0; i<candidates.size(); ++i) {
                row = candidates[i];
                row.eventID = eventID;
                fit.SetTrackProperties(row,quality,dEdxScale,tofSigmaPs,pidIons);
                if (std::isfinite(row.chi2Ndf)) {
                    diagnostics.chi2.Fill(row.chi2);
                    diagnostics.reduced.Fill(row.chi2Ndf);
                }
                FitQuality::FillFraction(diagnostics.purity,row.trackPurity);
                FitQuality::FillFraction(diagnostics.probability,row.pValue);
                FitQuality::FillFraction(diagnostics.genfitProbability,row.genfitPValue);
                const auto it = truthRows.find(row.trackID);
                if (it!=truthRows.end()) row.nCandidates = it->second.nCandidates;
                if (recoTracks.Fill()<0) return "Failed to write track";
            }
            for (const auto& pair : truthRows) {
                row = pair.second;
                if (row.parentID!=0) continue;
                fit.SetTrackProperties(row,quality,dEdxScale,tofSigmaPs,pidIons);
                if (particles.Fill()<0) throw std::runtime_error("Failed to write primary");
                rows.push_back(row);
            }
        }
        if (owners.Write()<=0 || particles.Write()<=0 || recoTracks.Write()<=0) throw std::runtime_error("Failed to write trees");
        TNamed("tracked",tracked.c_str()).Write();
        TNamed("tracking",config->GetTitle()).Write();
        TNamed("policy",policy.c_str()).Write();
        TParameter<double>("BzTesla",bz).Write();
        TNamed("pidCalibration",TPCParticleID::calibration).Write();
        TParameter<int>("pidIons",pidIons).Write();
        TNamed("performanceMode",ionMode ? "ion" : "elementary").Write();
        if (ionMode) {
            figureSuffixes.push_back("_dedx_ions.png");
            figureSuffixes.push_back("_species.png");
            if (fit.HasGenfit()) figureSuffixes.push_back("_ion_pid.png");
            for (const auto& s:speciesList) {
                if (std::none_of(rows.begin(),rows.end(),[&](const auto& r){return r.pdg==s.pdg;})) continue;
                const std::string prefix=std::string("_")+s.key;
                figureSuffixes.push_back(prefix+"_efficiency.png");
                figureSuffixes.push_back(prefix+"_resolution.png");
                if (fit.HasGenfit()) figureSuffixes.push_back(prefix+"_resolution_genfit.png");
            }
            for (const auto& suffix:figureSuffixes)
                if (fs::exists(figureStem+suffix)) return "Output already exists: "+figureStem+suffix;
        }
        generator.Plot(figureStem);
        diagnostics.Plot(figureStem);
        PlotPIDScores(rows,figureStem,ionMode,pidIons,dEdxScale,tofSigmaPs);
        Plot(rows,figureStem,policy,bz,different,tracks,fit.HasGenfit(),ionMode,dEdxScale,tofSigmaPs);
        for (const auto& suffix : figureSuffixes)
            if (!fs::is_regular_file(figureStem+suffix) || !fs::file_size(figureStem+suffix))
                return "Failed to write "+figureStem+suffix;
        if (file.TestBit(TFile::kWriteError)) throw std::runtime_error("Failed to write performance file");
        return {};
    };
    std::string error;
    try {
        error = process();
    } catch (const std::exception& e) {
        error = e.what();
    }
    file.Close();
    if (!error.empty()) {
        fs::remove(stem+".root");
        return error;
    }
    std::cout << "Saved " << stem << ".root" << std::endl;
    return {};
}
}
