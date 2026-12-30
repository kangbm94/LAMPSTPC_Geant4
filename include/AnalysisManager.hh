#ifndef ANALYSISMANAGER_H
#define ANALYSISMANAGER_H 1
#include "LAMPSParameterManager.hh"
#include <unordered_map>
#include <vector>
#include <string>
#include "TNtuple.h"
#include "TTree.h"
#include "TBranch.h"
#include "math.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TBranch.h"
#include "G4ThreeVector.hh"
#include "globals.hh"
#include "G4RunManager.hh"
#include "G4Event.hh"
class TFile;
class TTree;
class TH1F;
class TH2F;
class G4Track;
class AnalysisManager
{
	public:
    explicit AnalysisManager(long seed = 0);
    void SetGeneratorMode(const std::string& mode) { genMode = mode; }
    void RecordTrack(const G4Track& track);
					virtual ~AnalysisManager();
					void CreateFile(G4String name);
					void CreateQMDFile(G4String name);
					void CreateQMDFile(TFile* files);
					void SetFile(TFile* files);
					void CreateFile(G4String name,int njob,int nthread);
					void CloseFile();
					void BeginOfRun();
					void EndOfRun();
					void BeginOfEvent(const G4Event* anEvent);
					void EndOfEvent(const G4Event* anEvent);
					void Initialize();
					void ClearQMD();
	private:
    void CreateEventBranches();
    void RecordPrimaries(const G4Event& event);
    int eventID = 0, genN = 0;
    Long64_t genSeed;
    std::string genMode;
    std::vector<int> genPDG, genTrackID;
    std::vector<double> genPx, genPy, genPz, genX, genY, genZ;
    // Ion events can exceed the fixed-size legacy QMDB target arrays.
    std::vector<int> targetPDG, targetTrackID;
    std::vector<double> targetPx, targetPy, targetPz, targetX, targetY, targetZ;
    struct TrackData {
        std::vector<int> id, parentID, primaryID, pdg;
        std::vector<double> charge, px, py, pz, kineticEnergy, x, y, z, time;
        std::vector<std::string> creatorProcess;
        std::unordered_map<int, int> primaryByTrack;

        void Branch(TTree* tree);
        void Clear();
    } tracks;

    struct TOFData {
        std::vector<int> detector, segment, trackID, pdg, nSteps, nDaughterSteps;
        std::vector<double> charge, edep, time, x, y, z;

        void Branch(TTree* tree);
        void Clear();
    } tof;

    struct TPCData {
        std::vector<int> rawSector, rawLayer, rawRow, rawTrackID;
        std::vector<double> rawX, rawY, rawZ, rawEdep;
        std::vector<double> tpcX, tpcY;
        std::vector<int> tpcSector, tpcLayer, tpcRow, tpcNRaw;
        std::vector<double> tpcZ, tpcEdep;

        // Electron-mode vectors. One entry per centroid, per pad, and per
        // (pad hit, contributing centroid) respectively.
        std::vector<int> rawSource, rawNElectrons, padNElectrons;
        std::vector<int> contributor, contributorN;
        std::vector<double> contributorZ;
        // Pad i owns the half-open range [ownerOffset[i], ownerOffset[i+1]).
        std::vector<int> ownerOffset, ownerTrackID, ownerNElectrons;

        void Branch(TTree* tree, const std::string& prefix, bool electrons = false);
        void Clear();
        void Record(G4HCofThisEvent* event, const char* rawName, const char* padName);
    };
    TPCData tpc, smearedTPC;
    LAMPSParameterManager::TPCDiffusion diffusion;

					TFile *file;
					TTree *tree;
					G4int nev;
					G4int eng;
					G4int ntr;
					G4int pid;
					G4int seg;
					G4int rfl;
					G4double ix;
					G4double iy;
					G4double iz;
					G4double ipx;
					G4double ipy;
					G4double ipz;
					G4double x;
					G4double y;
					G4double z;
					G4double px;
					G4double py;
					G4double pz;
					G4double path;
					G4double gtime;
					G4double ltime;
				
					const static G4int buf_size=300;
					G4int QMDnp = 0;
					G4int QMDpid[buf_size];
					G4double QMDpx[buf_size];
					G4double QMDpy[buf_size];
					G4double QMDpz[buf_size];
					G4double QMDx[buf_size];
					G4double QMDy[buf_size];
					G4double QMDz[buf_size];
					G4double QMDpath[buf_size];
					G4double QMDtime[buf_size];
					G4int QMDtr[buf_size];

					G4int QMDBnp = 0;
					G4int QMDBpid[buf_size];
					G4double QMDBpx[buf_size];
					G4double QMDBpy[buf_size];
					G4double QMDBpz[buf_size];
					G4double QMDBx[buf_size];
					G4double QMDBy[buf_size];
					G4double QMDBz[buf_size];
					G4int QMDBtr[buf_size];



					G4int fillcnt=0;
					G4int writecnt=0;
					G4double tmpx=0;
					G4double tmpy=0;
					G4double tmpz=0;
					G4double tmpen=0;
};
#endif
