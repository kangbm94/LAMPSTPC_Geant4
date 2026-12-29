#pragma once
#include "TPCAnalysisManager.hh"
#include "TTree.h"
#include "TMath.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <memory>
#include <stdexcept>

namespace tpc_io {
using Ints = std::vector<int>;
using Reals = std::vector<double>;

inline std::string PadPrefix(TTree& tree, const std::string& source)
{
    if (source != "auto" && source != "smeared" && source != "unsmeared")
        throw std::invalid_argument("Choose auto, smeared or unsmeared");
    const bool smeared = source == "smeared" || (source == "auto" && tree.GetBranch("SmearedTPCx"));
    const std::string prefix = smeared ? "SmearedTPC" : "TPC";
    for (const auto* suffix : {"x","y","z","edep","sector","layer","row"})
        if (!tree.GetBranch((prefix+suffix).c_str()))
            throw std::runtime_error("Missing branch " + prefix + suffix);
    return prefix;
}

/// Reads one event of simulated or saved pad hits, including electron ownership when available.
struct PadReader {
    TTreeReader reader;
    TTreeReaderValue<int> eventID{reader, "eventID"};
    TTreeReaderValue<Reals> x, y, z, energy;
    TTreeReaderValue<Ints> sector, layer, row;
    std::unique_ptr<TTreeReaderValue<Ints>> electrons, ownerOffset, ownerID, ownerN;

    PadReader(TTree* tree, const std::string& p)
        : reader(tree), x(reader,(p=="hit" ? "hitX" : p+"x").c_str()),
          y(reader,(p=="hit" ? "hitY" : p+"y").c_str()),
          z(reader,(p=="hit" ? "hitZ" : p+"z").c_str()),
          energy(reader,(p=="hit" ? "hitEdep" : p+"edep").c_str()),
          sector(reader,(p=="hit" ? "hitSector" : p+"sector").c_str()),
          layer(reader,(p=="hit" ? "hitLayer" : p+"layer").c_str()),
          row(reader,(p=="hit" ? "hitRow" : p+"row").c_str())
    {
        const auto key = p=="hit" ? "hitNElectrons" : p+"nElectrons";
        if (tree->GetBranch(key.c_str()))
            electrons = std::make_unique<TTreeReaderValue<Ints>>(reader,key.c_str());
        if ((p=="SmearedTPC" || p=="hit") && tree->GetBranch("SmearedTPCownerOffset")) {
            ownerOffset = std::make_unique<TTreeReaderValue<Ints>>(reader,"SmearedTPCownerOffset");
            ownerID = std::make_unique<TTreeReaderValue<Ints>>(reader,"SmearedTPCownerTrackID");
            ownerN = std::make_unique<TTreeReaderValue<Ints>>(reader,"SmearedTPCownerNElectrons");
        }
    }

    TPCEvent Read(Long64_t entry)
    {
        if (reader.SetEntry(entry) != TTreeReader::kEntryValid)
            throw std::runtime_error("Cannot read entry " + std::to_string(entry));
        const auto n = x->size();
        if (y->size()!=n || z->size()!=n || energy->size()!=n || sector->size()!=n ||
            layer->size()!=n || row->size()!=n || (electrons && (**electrons).size()!=n))
            throw std::runtime_error("Inconsistent pad vectors at entry " + std::to_string(entry));
        TPCEvent event;
        event.eventID = *eventID;
        if (ownerOffset) {
            event.ownerOffset = **ownerOffset;
            event.ownerTrackID = **ownerID;
            event.ownerNElectrons = **ownerN;
        }
        event.hits.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            event.hits.push_back({sector->at(i),layer->at(i),row->at(i),x->at(i),y->at(i),
                                  z->at(i),energy->at(i),electrons ? (**electrons)[i] : -1});
        }
        return event;
    }
};

/// Stores reconstructed hits, clusters, tracks and their associations as flat ROOT
/// branches that can be read without a tracking dictionary.
struct TrackedEvent {
    int eventID = -1, nHits = 0, nClusters = 0, nTracks = 0;
    Ints hitSector, hitLayer, hitRow, hitNElectrons, hitCluster;
    Reals hitX, hitY, hitZ, hitEdep;
    Ints clusterLayer, clusterSectorMask, clusterNHits, clusterTrack;
    Reals clusterX, clusterY, clusterZ, clusterEdep, sigmaX, sigmaY, sigmaZ, covXY;
    Ints trackNClusters, trackClusterIndices, patternflag, sense, fitted, ndf, fitIterations, fitConverged;
    std::vector<std::string> method;
    Ints kalmanStatus;
    Reals kalmanP, kalmanSigmaP, kalmanMass, kalmanLoss, kx, ky, kz, kpx, kpy, kpz;
    Reals pullXY, pullZ, clusterChi2, chi2Ndf, pValue;
    Reals cx, cy, r, z0, dz, phi0, edep, dEdx, length, seedRms, seedChi2, chi2;

    void Bind(TTree& tree)
    {
        tree.Branch("eventID",&eventID,"eventID/I");
        tree.Branch("nHits",&nHits,"nHits/I");
        tree.Branch("nClusters",&nClusters,"nClusters/I");
        tree.Branch("nTracks",&nTracks,"nTracks/I");
        tree.Branch("hitSector",&hitSector);
        tree.Branch("hitLayer",&hitLayer);
        tree.Branch("hitRow",&hitRow);
        tree.Branch("hitX",&hitX);
        tree.Branch("hitY",&hitY);
        tree.Branch("hitZ",&hitZ);
        tree.Branch("hitEdep",&hitEdep);
        tree.Branch("hitNElectrons",&hitNElectrons);
        tree.Branch("hitCluster",&hitCluster);
        tree.Branch("clusterLayer",&clusterLayer);
        tree.Branch("clusterSectorMask",&clusterSectorMask);
        tree.Branch("clusterNHits",&clusterNHits);
        tree.Branch("clusterX",&clusterX);
        tree.Branch("clusterY",&clusterY);
        tree.Branch("clusterZ",&clusterZ);
        tree.Branch("clusterEdep",&clusterEdep);
        tree.Branch("clusterSigmaX",&sigmaX);
        tree.Branch("clusterSigmaY",&sigmaY);
        tree.Branch("clusterSigmaZ",&sigmaZ);
        tree.Branch("clusterCovXY",&covXY);
        tree.Branch("clusterTrack",&clusterTrack);
        tree.Branch("clusterPullXY",&pullXY);
        tree.Branch("clusterPullZ",&pullZ);
        tree.Branch("clusterChi2",&clusterChi2);
        tree.Branch("trackNClusters",&trackNClusters);
        tree.Branch("trackClusterIndices",&trackClusterIndices);
        tree.Branch("trackMethod",&method);
        tree.Branch("patternflag",&patternflag);
        tree.Branch("helix_cx",&cx);
        tree.Branch("helix_cy",&cy);
        tree.Branch("helix_r",&r);
        tree.Branch("helix_z0",&z0);
        tree.Branch("helix_dz",&dz);
        tree.Branch("helix_phi0",&phi0);
        tree.Branch("helix_sense",&sense);
        tree.Branch("trackEdep",&edep);
        tree.Branch("trackLength",&length);
        tree.Branch("trackdEdx",&dEdx);
        tree.Branch("trackSeedRms",&seedRms);
        tree.Branch("trackFitted",&fitted);
        tree.Branch("trackSeedChi2",&seedChi2);
        tree.Branch("trackChi2",&chi2);
        tree.Branch("trackNdf",&ndf);
        tree.Branch("trackChi2Ndf",&chi2Ndf);
        tree.Branch("trackPValue",&pValue);
        tree.Branch("trackFitIterations",&fitIterations);
        tree.Branch("trackFitConverged",&fitConverged);
        tree.Branch("trackKalmanStatus",&kalmanStatus);
        tree.Branch("trackKalmanP",&kalmanP);
        tree.Branch("trackKalmanSigmaP",&kalmanSigmaP);
        tree.Branch("trackKalmanMass",&kalmanMass);
        tree.Branch("trackKalmanLoss",&kalmanLoss);
        tree.Branch("trackKalmanX",&kx);
        tree.Branch("trackKalmanY",&ky);
        tree.Branch("trackKalmanZ",&kz);
        tree.Branch("trackKalmanPx",&kpx);
        tree.Branch("trackKalmanPy",&kpy);
        tree.Branch("trackKalmanPz",&kpz);
    }

    void Set(const TPCEvent& event, const TPCFitOptions& options)
    {
        *this = TrackedEvent{};
        eventID = event.eventID;
        nHits = event.hits.size();
        nClusters = event.clusters.size();
        nTracks = event.tracks.size();
        for (const auto& h : event.hits) {
            hitSector.push_back(h.sector);
            hitLayer.push_back(h.layer);
            hitRow.push_back(h.row);
            hitX.push_back(h.x);
            hitY.push_back(h.y);
            hitZ.push_back(h.z);
            hitEdep.push_back(h.edep);
            hitNElectrons.push_back(h.electrons);
        }
        hitCluster = event.hitCluster;
        for (const auto& c : event.clusters) {
            clusterLayer.push_back(c.layer);
            clusterSectorMask.push_back(c.sectorMask);
            clusterNHits.push_back(c.hitIndices.size());
            clusterX.push_back(c.x);
            clusterY.push_back(c.y);
            clusterZ.push_back(c.z);
            clusterEdep.push_back(c.edep);
            sigmaX.push_back(c.sigmaX);
            sigmaY.push_back(c.sigmaY);
            sigmaZ.push_back(c.sigmaZ);
            covXY.push_back(c.covXY);
        }
        clusterTrack = event.clusterTrack;
        trackNClusters = event.trackNClusters;
        constexpr double missing = std::numeric_limits<double>::quiet_NaN();
        pullXY.assign(nClusters,missing);
        pullZ.assign(nClusters,missing);
        for (const auto& t : event.tracks) {
            trackClusterIndices.insert(trackClusterIndices.end(),t.clusterIndices.begin(),t.clusterIndices.end());
            method.push_back(t.method);
            patternflag.push_back(t.patternflag);
            cx.push_back(t.helix_cx);
            cy.push_back(t.helix_cy);
            r.push_back(t.helix_r);
            z0.push_back(t.helix_z0);
            dz.push_back(t.helix_dz);
            phi0.push_back(t.phi0);
            sense.push_back(t.sense);
            edep.push_back(t.edep);
            length.push_back(t.length);
            dEdx.push_back(t.dEdx);
            seedRms.push_back(t.seedRms);
            fitted.push_back(t.fitted);
            seedChi2.push_back(t.seedChi2);
            chi2.push_back(t.chi2);
            ndf.push_back(t.ndf);
            const bool valid = t.fitted && t.ndf>0 && std::isfinite(t.chi2) && t.chi2>=0.;
            chi2Ndf.push_back(valid ? t.chi2/t.ndf : missing);
            pValue.push_back(valid ? TMath::Prob(t.chi2,t.ndf) : missing);
            if (valid) t.FillPulls(event.clusters,options,pullXY,pullZ);
            fitIterations.push_back(t.fitIterations);
            fitConverged.push_back(t.fitConverged);
            const auto& k=t.kalman;
            kalmanStatus.push_back(k.status);
            kalmanP.push_back(k.momentum);
            kalmanSigmaP.push_back(k.sigmaP);
            kalmanMass.push_back(k.mass);
            kalmanLoss.push_back(k.loss);
            kx.push_back(k.position.X());
            ky.push_back(k.position.Y());
            kz.push_back(k.position.Z());
            kpx.push_back(k.momentum*k.direction.X());
            kpy.push_back(k.momentum*k.direction.Y());
            kpz.push_back(k.momentum*k.direction.Z());
        }
        for (int i=0; i<nClusters; ++i)
            clusterChi2.push_back(pullXY[i]*pullXY[i]+pullZ[i]*pullZ[i]);
    }
};
}
