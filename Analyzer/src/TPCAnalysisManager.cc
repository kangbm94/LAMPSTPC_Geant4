#include "../include/TPCTruthIO.hh"
#include "../include/TPCAnalysisManager.hh"
#ifdef LAMPS_HAS_GENFIT
#include "GenfitManager.hh"
#endif
#include "TDirectory.h"
#include "TFile.h"
#include "TNamed.h"
#include "TROOT.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <filesystem>
#include <future>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace {
// Only owned event data crosses the thread boundary. The caller keeps futures
// in input order and limits the number of events awaiting output.
class EventWorkers {
    std::mutex mutex;
    std::condition_variable ready;
    std::deque<std::packaged_task<TPCEvent()>> jobs;
    std::vector<std::thread> threads;
    bool stopping = false;

    void Work()
    {
        for (;;) {
            std::packaged_task<TPCEvent()> job;
            {
                std::unique_lock<std::mutex> lock(mutex);
                ready.wait(lock,[this]{ return stopping || !jobs.empty(); });
                if (stopping) return;
                job = std::move(jobs.front());
                jobs.pop_front();
            }
            job(); // Exceptions propagate to the writer through future::get().
        }
    }

public:
    void Start(int n)
    {
        for (int i=0; i<n; ++i) threads.emplace_back([this]{ Work(); });
    }

    std::future<TPCEvent> Submit(const TPCAnalysisManager& manager, TPCEvent event)
    {
        std::packaged_task<TPCEvent()> job([&manager,event=std::move(event)]() mutable {
            manager.Reconstruct(event);
            return std::move(event);
        });
        auto result = job.get_future();
        {
            std::lock_guard<std::mutex> lock(mutex);
            jobs.push_back(std::move(job));
        }
        ready.notify_one();
        return result;
    }

    ~EventWorkers()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = true;
        }
        ready.notify_all();
        for (auto& thread : threads) thread.join();
    }
};
}

TPCAnalysisManager::TPCAnalysisManager(const std::string& method)
    : recognition(TPCPatternRecognition::Make(method)) {}

std::shared_ptr<GenfitManager> TPCAnalysisManager::OpenGenfit() const
{
    if (genfit.geometry.empty()) return {};
    if (energyLoss.enabled) throw std::invalid_argument("Choose either GenFit or the P20 Kalman filter");
#ifdef LAMPS_HAS_GENFIT
    if (liveGenfit_) return liveGenfit_;
    auto manager=std::make_shared<GenfitManager>();
    manager->Initialize(genfit.geometry,energyLoss.bz,genfit.covariance,fit,genfit.absPdg,genfit.retryScale,genfit.ions,
                        genfit.useTOF,genfit.tofSigmaPs);
    return manager;
#else
    throw std::runtime_error("GenFit requires the compiled Analyzer with LAMPS_WITH_GENFIT=ON");
#endif
}

void TPCAnalysisManager::InitializeGenfit()
{
    liveGenfit_=OpenGenfit();
}

void TPCAnalysisManager::Process(TPCEvent& event) const
{
    auto manager=OpenGenfit();
    Reconstruct(event);
#ifdef LAMPS_HAS_GENFIT
    if (manager) manager->Process(event);
#endif
}

void TPCAnalysisManager::Reconstruct(TPCEvent& event) const
{
    event.clusters = clustering.Run(event.hits);
    event.tracks = recognition.Run(event.clusters);
    secondarySearch.Run(event.clusters,event.tracks,recognition.options);
    fit.Run(event.clusters,event.tracks);
    finalization.Run(event.clusters,event.tracks,fit,recognition.options.minClusters);
    event.Associate();
    if (energyLoss.enabled) energyLoss.Run(event.clusters,event.tracks,fit);
}

// Truth enters only after track selection and fitting are complete.
void TPCEvent::Associate()
{
    hitCluster.assign(hits.size(),-1);
    for (size_t c=0; c<clusters.size(); ++c)
        for (int h : clusters[c].hitIndices) hitCluster.at(h) = c;
    clusterTrack.assign(clusters.size(),-1);
    trackNClusters.clear();
    for (size_t t=0; t<tracks.size(); ++t) {
        trackNClusters.push_back(tracks[t].clusterIndices.size());
        for (int c : tracks[t].clusterIndices) {
            if (clusterTrack.at(c)!=-1) throw std::logic_error("Repeated track cluster");
            clusterTrack[c] = t;
        }
    }
    if (ownerOffset.empty()) return;
    std::vector<int> counts;
    counts.reserve(hits.size());
    for (const auto& h : hits) counts.push_back(h.electrons);
    ownership = tpc_performance::Vote(ownerOffset,ownerTrackID,ownerNElectrons,counts,
                                      hitCluster,clusterTrack,trackNClusters);
    const auto quality = tpc_performance::Quality(ownership.cluster.id,clusterTrack,
                                                   trackNClusters,ownership.byCluster.id);
    for (size_t t=0; t<tracks.size(); ++t) tracks[t].truth = quality[t];
}

std::string TPCAnalysisManager::DefaultOutput(const std::string& input)
{
    const std::filesystem::path path(input);
    return (path.parent_path() / (path.stem().string() + "_tracked.root")).string();
}

void TPCAnalysisManager::Run(const std::string& input, const std::string& output,
                             const std::string& source, const std::function<void()>& poll) const
{
    if (!energyLoss.Valid()) throw std::invalid_argument("Invalid Kalman field or mass");
    if (workers < 1) throw std::invalid_argument("Tracking requires at least one worker");
    if (!std::isfinite(fit.resolution) || fit.resolution <= 0. || !std::isfinite(fit.readoutZ))
        throw std::invalid_argument("Expected a finite, positive resolution and finite readout Z");
    if (workers > 1) ROOT::EnableThreadSafety();
    namespace fs = std::filesystem;
    TDirectory::TContext context;
    std::unique_ptr<TFile> file(TFile::Open(input.c_str(),"READ"));
    if (!file || file->IsZombie()) throw std::runtime_error("Cannot open " + input);
    auto* data = file->Get<TTree>("tree");
    if (!data || !data->GetBranch("eventID")) throw std::runtime_error("Expected tree with eventID");
    const auto prefix = tpc_io::PadPrefix(*data,source);
    tpc_io::PadReader reader(data,prefix);
    const std::string name = output.empty() ? DefaultOutput(input) : output;
    if (fs::exists(name)) throw std::runtime_error("Output already exists: " + name);
    auto genfitManager=OpenGenfit();
    std::unique_ptr<TFile> out(TFile::Open(name.c_str(),"CREATE"));
    if (!out || out->IsZombie()) throw std::runtime_error("Cannot create " + name);
    std::size_t tracks = 0, clusters = 0, fitted = 0, corrected = 0, genfitConverged = 0;
    try {
        tpc_io::TrackedEvent row;
        TTree tree("tree","LAMPS TPC tracking");
        row.Bind(tree);
#ifdef LAMPS_HAS_GENFIT
        tpc_performance::TOFMatcher::HitReader tof(reader.reader,*data);
        if (genfitManager) genfitManager->Bind(tree);
#endif
        tpc_io::TruthWriter truth(*data,reader,tree);
        const auto total = data->GetEntries();
        const int active = std::min<Long64_t>(workers,total);
        EventWorkers pool;
        std::deque<std::future<TPCEvent>> pending;
        Long64_t next = 0;
        if (active > 1) pool.Start(active);
        using Clock = std::chrono::steady_clock;
        auto lastReport = Clock::now();
        const auto start = lastReport;
        std::cout << "Tracking " << total << " events with " << active
                  << (active==1 ? " worker" : " workers") << " into " << name << std::endl;
        for (Long64_t i = 0; i < total; ++i) {
            TPCEvent event;
            if (active <= 1) {
                event = reader.Read(i);
                Reconstruct(event);
            } else {
                // Keep one event running and one queued per worker at most.
                while (next < total && pending.size() < 2u*active)
                    pending.emplace_back(pool.Submit(*this,reader.Read(next++)));
                auto& first = pending.front();
                while (poll && first.wait_for(std::chrono::milliseconds(50)) == std::future_status::timeout)
                    poll();
                event = first.get();
                pending.pop_front();
                // TruthWriter reads its generator, raw and TOF branches lazily.
                // Restore the matching input entry after reading ahead on pads.
                if (reader.reader.SetEntry(i) != TTreeReader::kEntryValid || *reader.eventID != event.eventID)
                    throw std::runtime_error("Cannot restore input entry " + std::to_string(i));
            }
            // Keep TGeo navigation on the initializing thread. Workers continue
            // reconstructing the next events while the correction runs.
#ifdef LAMPS_HAS_GENFIT
            if (genfitManager) {
                if (genfit.useTOF && !genfit.absPdg) event.tofHits=tof.Read();
                genfitConverged+=genfitManager->Process(event);
            }
#endif
            row.Set(event,fit);
            truth.Set(event);
            if (tree.Fill() < 0) throw std::runtime_error("Failed to fill output tree");
            tracks += event.tracks.size();
            for (const auto& t : event.tracks) {
                fitted += t.fitted;
                corrected += t.kalman.status==TPCKalmanResult::Success;
            }
            clusters += event.clusters.size();
            const auto now = Clock::now();
            const auto done = i+1;
            if (done == 1 || done == total || now-lastReport >= std::chrono::seconds(5)) {
                const double elapsed = std::chrono::duration<double>(now-start).count();
                std::cout << "Processed " << done << "/" << total << " events ("
                          << 100*done/total << "%), " << fitted << " tracks fitted";
                if (done > 1 && done < total) {
                    const auto left = static_cast<long long>(elapsed*(total-done)/done);
                    std::cout << ", about " << left/60 << "m " << left%60 << "s remaining";
                }
                std::cout << std::endl;
                lastReport = now;
            }
            if (poll) poll();
        }
        out->cd();
        std::ostringstream config;
        const auto recovery=finalization.Pass(fit,recognition.options.minClusters);
        config << "source=" << prefix << " maxZSpan=" << clustering.maxZSpan
               << " clustering=singleLinkage crossSectors=" << clustering.crossSectors << " padSigmaZ=" << clustering.padSigmaZ
               << " methods=" << recognition.Methods()
               << " secondarySearch=" << (secondarySearch.enabled ? "secondaryHough" : "off")
               << ' ' << recovery.Metadata()
               << " xyTolerance=" << recognition.options.xyTolerance
               << " zTolerance=" << recognition.options.zTolerance
               << " maxSeedRms=" << recognition.options.maxSeedRms
               << " minClusters=" << recognition.options.minClusters
               << " maxMissingLayers=" << recognition.options.maxMissingLayers
               << ' ' << TPCHelixTrack::dEdxMetadata
               << ' ' << fit.Metadata() << ' ' << (genfitManager ? "energyLoss=genfit" : energyLoss.Metadata());
        if (!genfit.geometry.empty()) {
            config<<std::setprecision(17)<<" genfitCovariance="<<genfit.covariance<<" genfitAbsPdg="<<genfit.absPdg
                  <<" genfitIons="<<genfit.ions<<" genfitBz="<<energyLoss.bz<<" genfitReference=beamAxis genfitRetryScale="<<genfit.retryScale
                  <<genfit.PIDMetadata();
            if (TNamed("genfitGeometry",fs::absolute(genfit.geometry).c_str()).Write()<=0)
                throw std::runtime_error("Failed to write GenFit geometry reference");
        }
        if ((recovery.removal.enabled || recovery.assign) &&
            TNamed("refit",recovery.Description().c_str()).Write() <= 0)
            throw std::runtime_error("Failed to write recovery settings");
        if (tree.Write() <= 0 || TNamed("input",input.c_str()).Write() <= 0 ||
            TNamed("tracking",config.str().c_str()).Write() <= 0 || out->TestBit(TFile::kWriteError))
            throw std::runtime_error("Failed to write " + name);
    } catch (...) {
        out.reset();
        fs::remove(name);
        throw;
    }
    out->Close();
    std::cout << name << " (" << prefix << "): " << data->GetEntries() << " events, "
              << clusters << " clusters, " << fitted << "/" << tracks << " tracks fitted";
    if (energyLoss.enabled) std::cout << ", " << corrected << " Kalman corrections";
    if (!genfit.geometry.empty()) std::cout << ", " << genfitConverged << "/" << fitted << " GenFit converged";
    std::cout << '\n';
}
