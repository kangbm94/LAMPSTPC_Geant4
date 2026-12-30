#include "AnalysisManager.hh"
#include "G4SDManager.hh"
#include "LAMPSTOFHit.hh"
#include "LAMPSTPCSD.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "TargetHit.hh"
#include "G4UnitsTable.hh"
#include <sstream>
#include <filesystem>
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
AnalysisManager::AnalysisManager(long seed) : genSeed(seed)
{
	fillcnt=0;
}
AnalysisManager::~AnalysisManager()
{
}
void AnalysisManager::Initialize(){
	nev=-9999;eng=-9999;ntr=-9999;pid=-9999;seg=-9999;rfl=-9999;
	ipx=-9999;ipy=-9999;ipz=-9999;ix=-9999;iy=-9999;iz=-9999;px=-9999;py=-9999;pz=-9999;x=-9999;y=-9999;z=-9999;
	path=-9999;gtime=-9999;
}

void AnalysisManager::CreateEventBranches()
{
    // One entry per event. Momenta in GeV/c, positions in mm, deposits in eV.
    tree->Branch("eventID", &eventID, "eventID/I");
    tree->Branch("genMode", &genMode);
    tree->Branch("genSeed", &genSeed, "genSeed/L");
    tree->Branch("genN", &genN, "genN/I");
    tree->Branch("genPDG", &genPDG);
    tree->Branch("genTrackID", &genTrackID);
    tree->Branch("genPx", &genPx);
    tree->Branch("genPy", &genPy);
    tree->Branch("genPz", &genPz);
    tree->Branch("genX", &genX);
    tree->Branch("genY", &genY);
    tree->Branch("genZ", &genZ);
    tree->Branch("TargetPDG", &targetPDG);
    tree->Branch("TargetTrackID", &targetTrackID);
    tree->Branch("TargetPx", &targetPx);
    tree->Branch("TargetPy", &targetPy);
    tree->Branch("TargetPz", &targetPz);
    tree->Branch("TargetX", &targetX);
    tree->Branch("TargetY", &targetY);
    tree->Branch("TargetZ", &targetZ);
    tof.Branch(tree);
    tpc.Branch(tree, "");
    diffusion = gParamManager.GEOM.Diffusion();
    if (diffusion.UsesElectrons()) tracks.Branch(tree);
    smearedTPC.Branch(tree, "Smeared", diffusion.UsesElectrons());
    tree->Branch("TPCSmearingMode", &diffusion.mode);
    tree->Branch("TPCElectronThreshold", &diffusion.electronThreshold, "TPCElectronThreshold/I");
    tree->Branch("TPCWValue", &diffusion.wValue, "TPCWValue/D");
    tree->Branch("TPCReadoutZ", &diffusion.readoutZ, "TPCReadoutZ/D");
    tree->Branch("TPCDiffusionT", &diffusion.transverse, "TPCDiffusionT/D");
    tree->Branch("TPCDiffusionL", &diffusion.longitudinal, "TPCDiffusionL/D");
}

void AnalysisManager::TrackData::Branch(TTree* tree)
{
    tree->Branch("G4TrackID", &id);
    tree->Branch("G4TrackParentID", &parentID);
    tree->Branch("G4TrackPrimaryID", &primaryID);
    tree->Branch("G4TrackPDG", &pdg);
    tree->Branch("G4TrackCharge", &charge);
    tree->Branch("G4TrackPx", &px);
    tree->Branch("G4TrackPy", &py);
    tree->Branch("G4TrackPz", &pz);
    tree->Branch("G4TrackKineticEnergy", &kineticEnergy);
    tree->Branch("G4TrackX", &x);
    tree->Branch("G4TrackY", &y);
    tree->Branch("G4TrackZ", &z);
    tree->Branch("G4TrackTime", &time);
    tree->Branch("G4TrackCreatorProcess", &creatorProcess);
}

void AnalysisManager::TrackData::Clear()
{
    id.clear();
    parentID.clear();
    primaryID.clear();
    pdg.clear();
    charge.clear();
    px.clear();
    py.clear();
    pz.clear();
    kineticEnergy.clear();
    x.clear();
    y.clear();
    z.clear();
    time.clear();
    creatorProcess.clear();
    primaryByTrack.clear();
}

void AnalysisManager::RecordTrack(const G4Track& track)
{
    if (!diffusion.UsesElectrons()) return;

    const int id = track.GetTrackID();
    const int parent = track.GetParentID();
    // A suspended track can be stacked again. Keep only its production state.
    auto [entry, first] = tracks.primaryByTrack.emplace(id, id);
    if (!first) return;
    if (parent != 0) {
        const auto ancestor = tracks.primaryByTrack.find(parent);
        entry->second = ancestor == tracks.primaryByTrack.end() ? -1 : ancestor->second;
    }

    const auto p = track.GetMomentum();
    const auto& vertex = track.GetPosition();
    const auto* creator = track.GetCreatorProcess();
    tracks.id.push_back(id);
    tracks.parentID.push_back(parent);
    tracks.primaryID.push_back(entry->second);
    tracks.pdg.push_back(track.GetDefinition()->GetPDGEncoding());
    tracks.charge.push_back(track.GetDynamicParticle()->GetCharge() / eplus);
    tracks.px.push_back(p.x() / GeV);
    tracks.py.push_back(p.y() / GeV);
    tracks.pz.push_back(p.z() / GeV);
    tracks.kineticEnergy.push_back(track.GetKineticEnergy() / GeV);
    tracks.x.push_back(vertex.x() / mm);
    tracks.y.push_back(vertex.y() / mm);
    tracks.z.push_back(vertex.z() / mm);
    tracks.time.push_back(track.GetGlobalTime() / ns);
    if (creator) tracks.creatorProcess.push_back(creator->GetProcessName());
    else tracks.creatorProcess.emplace_back(parent == 0 ? "primary" : "unknown");
}

void AnalysisManager::TOFData::Branch(TTree* tree)
{
    // One entry per charged family and bar. Units: e, eV, ns, mm.
    tree->Branch("TOFDetector", &detector); // 0 BTOF, 1 FTOF
    tree->Branch("TOFSegment", &segment);   // zero-based physical bar number
    tree->Branch("TOFTrackID", &trackID);
    tree->Branch("TOFPDG", &pdg);
    tree->Branch("TOFCharge", &charge);
    tree->Branch("TOFEdep", &edep);
    tree->Branch("TOFTime", &time);
    tree->Branch("TOFX", &x);
    tree->Branch("TOFY", &y);
    tree->Branch("TOFZ", &z);
    tree->Branch("TOFNSteps", &nSteps);
    tree->Branch("TOFNDaughterSteps", &nDaughterSteps);
}

void AnalysisManager::TOFData::Clear()
{
    detector.clear();
    segment.clear();
    trackID.clear();
    pdg.clear();
    charge.clear();
    edep.clear();
    time.clear();
    x.clear();
    y.clear();
    z.clear();
    nSteps.clear();
    nDaughterSteps.clear();
}

void AnalysisManager::TPCData::Branch(TTree* tree, const std::string& prefix, bool electrons)
{
    tree->Branch((prefix + "TPCrawX").c_str(), &rawX);
    tree->Branch((prefix + "TPCrawY").c_str(), &rawY);
    tree->Branch((prefix + "TPCrawZ").c_str(), &rawZ);
    tree->Branch((prefix + "TPCrawEdep").c_str(), &rawEdep);
    tree->Branch((prefix + "TPCrawSector").c_str(), &rawSector);
    tree->Branch((prefix + "TPCrawLayer").c_str(), &rawLayer);
    tree->Branch((prefix + "TPCrawRow").c_str(), &rawRow);
    tree->Branch((prefix + "TPCrawTrackID").c_str(), &rawTrackID);
    tree->Branch((prefix + "TPCx").c_str(), &tpcX);
    tree->Branch((prefix + "TPCy").c_str(), &tpcY);
    tree->Branch((prefix + "TPCsector").c_str(), &tpcSector);
    tree->Branch((prefix + "TPClayer").c_str(), &tpcLayer);
    tree->Branch((prefix + "TPCrow").c_str(), &tpcRow);
    tree->Branch((prefix + "TPCz").c_str(), &tpcZ);
    tree->Branch((prefix + "TPCedep").c_str(), &tpcEdep);
    tree->Branch((prefix + "TPCnRaw").c_str(), &tpcNRaw);
    if (electrons) {
        tree->Branch("SmearedTPCrawSourceIndex", &rawSource);
        tree->Branch("SmearedTPCrawNElectrons", &rawNElectrons);
        tree->Branch("SmearedTPCnElectrons", &padNElectrons);
        // Read SmearedTPCnRaw[i] consecutive contributions for pad hit i.
        tree->Branch("SmearedTPCcontributorIndex", &contributor);
        tree->Branch("SmearedTPCcontributorNElectrons", &contributorN);
        tree->Branch("SmearedTPCcontributorZ", &contributorZ);
        tree->Branch("SmearedTPCownerOffset", &ownerOffset);
        tree->Branch("SmearedTPCownerTrackID", &ownerTrackID);
        tree->Branch("SmearedTPCownerNElectrons", &ownerNElectrons);
    }
}

void AnalysisManager::RecordPrimaries(const G4Event& event)
{
    eventID = event.GetEventID();
    genPDG.clear();
    genTrackID.clear();
    genPx.clear();
    genPy.clear();
    genPz.clear();
    genX.clear();
    genY.clear();
    genZ.clear();
    // Read the actual Geant4 primaries, including all vertices in file-driven events.
    for (int i = 0; i < event.GetNumberOfPrimaryVertex(); ++i) {
        const auto* vertex = event.GetPrimaryVertex(i);
        for (auto* p = vertex->GetPrimary(); p; p = p->GetNext()) {
            const auto momentum = p->GetMomentum();
            genPDG.push_back(p->GetPDGcode());
            genTrackID.push_back(p->GetTrackID());
            genPx.push_back(momentum.x() / GeV);
            genPy.push_back(momentum.y() / GeV);
            genPz.push_back(momentum.z() / GeV);
            genX.push_back(vertex->GetX0() / mm);
            genY.push_back(vertex->GetY0() / mm);
            genZ.push_back(vertex->GetZ0() / mm);
        }
    }
    genN = static_cast<int>(genPDG.size());
}

void AnalysisManager::TPCData::Clear()
{
    rawX.clear();
    rawY.clear();
    rawZ.clear();
    rawEdep.clear();
    rawSector.clear();
    rawLayer.clear();
    rawRow.clear();
    rawTrackID.clear();
    tpcX.clear();
    tpcY.clear();
    tpcSector.clear();
    tpcLayer.clear();
    tpcRow.clear();
    tpcZ.clear();
    tpcEdep.clear();
    tpcNRaw.clear();
    rawSource.clear();
    rawNElectrons.clear();
    padNElectrons.clear();
    contributor.clear();
    contributorN.clear();
    contributorZ.clear();
    ownerOffset.assign(1, 0);
    ownerTrackID.clear();
    ownerNElectrons.clear();
}

void AnalysisManager::ClearQMD(){
    tof.Clear();
    tpc.Clear();
    smearedTPC.Clear();
	QMDnp=0;
	QMDBnp=0;
	for(int i=0;i<buf_size;i++){
		QMDpx[i]=0;
		QMDpy[i]=0;
		QMDpz[i]=0;
		QMDx[i]=0;
		QMDy[i]=0;
		QMDz[i]=0;
		QMDtr[i]=0;
		QMDpath[i]=0;
		QMDtime[i]=0;
		QMDBpx[i]=0;
		QMDBpy[i]=0;
		QMDBpz[i]=0;
		QMDBx[i]=0;
		QMDBy[i]=0;
		QMDBz[i]=0;
		QMDBtr[i]=0;
	}

}
void AnalysisManager::SetFile(TFile* files){
	file=files;
	tree = new TTree("tree","tree");
	tree->Branch("nev",&nev,"nev/I");
	tree->Branch("pid",&pid,"pid/I");
	tree->Branch("ipx",&ipx,"ipx/D");
	tree->Branch("ipy",&ipy,"ipy/D");
	tree->Branch("ipz",&ipz,"ipz/D");
	tree->Branch("ix",&ix,"ix/D");
	tree->Branch("iy",&iy,"iy/D");
	tree->Branch("iz",&iz,"iz/D");
	tree->Branch("px",&px,"px/D");
	tree->Branch("py",&py,"py/D");
	tree->Branch("pz",&pz,"pz/D");
	tree->Branch("x",&x,"x/D");
	tree->Branch("y",&y,"y/D");
	tree->Branch("z",&z,"z/D");
	tree->Branch("gtime",&gtime,"gtime/D");
//	std::cout<<"file created with name "<<filename<<" in directory "<<dirname<<std::endl;
}
void AnalysisManager::CreateFile(G4String filename)
{
	G4String dirname = "./Out/";
	std::filesystem::create_directories(dirname.c_str());
	G4String name=dirname+filename;
	file = new TFile(name,"write");
	tree = new TTree("tree","tree");
	tree->Branch("nev",&nev,"nev/I");
	tree->Branch("pid",&pid,"pid/I");
	tree->Branch("ipx",&ipx,"px/D");
	tree->Branch("ipy",&ipy,"py/D");
	tree->Branch("ipz",&ipz,"pz/D");
	tree->Branch("px",&px,"px/D");
	tree->Branch("py",&py,"py/D");
	tree->Branch("pz",&pz,"pz/D");
	tree->Branch("x",&x,"x/D");
	tree->Branch("y",&y,"y/D");
	tree->Branch("z",&z,"z/D");
	tree->Branch("gtime",&gtime,"gtime/D");
	std::cout<<"file created with name "<<filename<<" in directory "<<dirname<<std::endl;
}


void AnalysisManager::CreateQMDFile(G4String filename)
{
	G4String dirname = "./Out/";
	std::filesystem::create_directories(dirname.c_str());
	G4String name=dirname+filename;
	file = new TFile(name,"recreate");
	tree = new TTree("tree","tree");
	CreateEventBranches();
	tree->Branch("QMDnp",&QMDnp,"QMDnp/I");
	tree->Branch("QMDpid",QMDpid,"QMDpid[QMDnp]/I");
	tree->Branch("QMDtr",QMDtr,"QMDtr[QMDnp]/I");
	tree->Branch("QMDpx",QMDpx,"QMDpx[QMDnp]/D");
	tree->Branch("QMDpy",QMDpy,"QMDpy[QMDnp]/D");
	tree->Branch("QMDpz",QMDpz,"QMDpz[QMDnp]/D");
	tree->Branch("QMDx",QMDx,"QMDx[QMDnp]/D");
	tree->Branch("QMDy",QMDy,"QMDy[QMDnp]/D");
	tree->Branch("QMDz",QMDz,"QMDz[QMDnp]/D");
	tree->Branch("QMDpath",QMDpath,"QMDpath[QMDnp]/D");
	tree->Branch("QMDtime",QMDtime,"QMDtime[QMDnp]/D");
	
	tree->Branch("QMDBnp",&QMDBnp,"QMDBnp/I");
	tree->Branch("QMDBpid",QMDBpid,"QMDBpid[QMDBnp]/I");
	tree->Branch("QMDBtr",QMDBtr,"QMDBtr[QMDBnp]/I");
	tree->Branch("QMDBpx",QMDBpx,"QMDBpx[QMDBnp]/D");
	tree->Branch("QMDBpy",QMDBpy,"QMDBpy[QMDBnp]/D");
	tree->Branch("QMDBpz",QMDBpz,"QMDBpz[QMDBnp]/D");
	tree->Branch("QMDBx",QMDBx,"QMDBx[QMDBnp]/D");
	tree->Branch("QMDBy",QMDBy,"QMDBy[QMDBnp]/D");
	tree->Branch("QMDBz",QMDBz,"QMDBz[QMDBnp]/D");
	
	std::cout<<"file created with name "<<filename<<" in directory "<<dirname<<std::endl;
}
void AnalysisManager::CreateQMDFile(TFile* files)
{
	file = files;
	tree = new TTree("tree","tree");
	CreateEventBranches();
	tree->Branch("QMDnp",&QMDnp,"QMDnp/I");
	tree->Branch("QMDpid",QMDpid,"QMDpid[QMDnp]/I");
	tree->Branch("QMDtr",QMDtr,"QMDtr[QMDnp]/I");
	tree->Branch("QMDpx",QMDpx,"QMDpx[QMDnp]/D");
	tree->Branch("QMDpy",QMDpy,"QMDpy[QMDnp]/D");
	tree->Branch("QMDpz",QMDpz,"QMDpz[QMDnp]/D");
	tree->Branch("QMDx",QMDx,"QMDx[QMDnp]/D");
	tree->Branch("QMDy",QMDy,"QMDy[QMDnp]/D");
	tree->Branch("QMDz",QMDz,"QMDz[QMDnp]/D");
	tree->Branch("QMDpath",QMDpath,"QMDpath[QMDnp]/D");
	tree->Branch("QMDtime",QMDtime,"QMDtime[QMDnp]/D");
	
	tree->Branch("QMDBnp",&QMDBnp,"QMDBnp/I");
	tree->Branch("QMDBpid",QMDBpid,"QMDBpid[QMDBnp]/I");
	tree->Branch("QMDBtr",QMDBtr,"QMDBtr[QMDBnp]/I");
	tree->Branch("QMDBpx",QMDBpx,"QMDBpx[QMDBnp]/D");
	tree->Branch("QMDBpy",QMDBpy,"QMDBpy[QMDBnp]/D");
	tree->Branch("QMDBpz",QMDBpz,"QMDBpz[QMDBnp]/D");
	tree->Branch("QMDBx",QMDBx,"QMDBx[QMDBnp]/D");
	tree->Branch("QMDBy",QMDBy,"QMDBy[QMDBnp]/D");
	tree->Branch("QMDBz",QMDBz,"QMDBz[QMDBnp]/D");
	
}



void AnalysisManager::CloseFile()
{
	file->Close();
}
void AnalysisManager::BeginOfRun()
{
	G4cout<<"[AnaMan]: Begin of Run"<<G4endl;
}
void AnalysisManager::EndOfRun()
{
	G4cout<<"[AnaMan]: End of Run"<<G4endl;
	file->Write();
	std::cout<<"file written"<<std::endl;
	//	file->Close();
}

void AnalysisManager::BeginOfEvent(const G4Event* anEvent)
{
    // Track IDs restart for each event. Hit data is collected later in EndOfEvent.
    tracks.Clear();
    Initialize();
}

void AnalysisManager::EndOfEvent(const G4Event* anEvent)
{
	ClearQMD();
	G4HCofThisEvent* HCTE = anEvent->GetHCofThisEvent();
	if(!HCTE)
	{
		G4cout<<"[AnaMan]: No HC in this evnet "<<G4endl;
		return;
	}
	G4SDManager *SDMan = G4SDManager::GetSDMpointer();
	TargetHitsCollection *TargetHC=0;
	LAMPSTOFHitsCollection *ToFHC=0;
	G4int colIdTarget= SDMan->GetCollectionID("TargetCollection");
	G4int colIdToF= SDMan->GetCollectionID("LAMPSTOFCollection");
	if(colIdTarget>=0)
	{
		TargetHC=dynamic_cast<TargetHitsCollection*>(HCTE->GetHC(colIdTarget));
	}
	if(colIdToF>=0)
	{
		ToFHC=dynamic_cast<LAMPSTOFHitsCollection*>(HCTE->GetHC(colIdToF));
	}
	if (!TargetHC || !ToFHC) {
		G4Exception("AnalysisManager::EndOfEvent", "LAMPSMC001", FatalException,
		            "Missing target or TOF hit collection.");
		return;
	}
    const auto nTarget = TargetHC->entries();
    targetPDG.resize(nTarget);
    targetTrackID.resize(nTarget);
    targetPx.resize(nTarget);
    targetPy.resize(nTarget);
    targetPz.resize(nTarget);
    targetX.resize(nTarget);
    targetY.resize(nTarget);
    targetZ.resize(nTarget);
    for (std::size_t i = 0; i < nTarget; ++i) {
        auto* hit = (*TargetHC)[i];
        const auto pos = hit->GetPos();
        const auto mom = hit->GetMom();
        targetPDG[i] = hit->GetPartID();
        targetTrackID[i] = hit->GetTrackNo();
        targetPx[i] = mom.x() / GeV;
        targetPy[i] = mom.y() / GeV;
        targetPz[i] = mom.z() / GeV;
        targetX[i] = pos.x() / mm;
        targetY[i] = pos.y() / mm;
        targetZ[i] = pos.z() / mm;

        // Preserve the legacy capacity and native Geant4 units (MeV/c, mm).
        if (QMDBnp == buf_size) continue;
        const int j = QMDBnp++;
        QMDBpid[j] = targetPDG[i];
        QMDBtr[j] = targetTrackID[i];
        QMDBpx[j] = mom.x();
        QMDBpy[j] = mom.y();
        QMDBpz[j] = mom.z();
        QMDBx[j] = pos.x();
        QMDBy[j] = pos.y();
        QMDBz[j] = pos.z();
    }
    // Existing QMD readers use 300-element buffers. Keep their layout while
    // storing every hit in the variable-length TOF vectors.
    if (ToFHC->entries() > buf_size) {
        G4Exception("AnalysisManager::EndOfEvent", "LAMPSMC003", JustWarning,
                    "Legacy QMD arrays limited to 300 hits. TOF vectors contain all hits.");
    }
    for (const auto* hit : *ToFHC->GetVector()) {
        const auto& pos = hit->GetPos();
        tof.detector.push_back(hit->GetDetectorID());
        tof.segment.push_back(hit->GetSegmentID());
        tof.trackID.push_back(hit->GetTrackNo());
        tof.pdg.push_back(hit->GetPartID());
        tof.charge.push_back(hit->GetCharge() / eplus);
        tof.edep.push_back(hit->GetEdep() / eV);
        tof.time.push_back(hit->GetGlobalTime() / ns);
        tof.x.push_back(pos.x() / mm);
        tof.y.push_back(pos.y() / mm);
        tof.z.push_back(pos.z() / mm);
        tof.nSteps.push_back(hit->GetNSteps());
        tof.nDaughterSteps.push_back(hit->GetNDaughterSteps());

        if (QMDnp == buf_size) continue;
        const int i = QMDnp++;
        const auto& mom = hit->GetMom();
        QMDpx[i] = mom.x();
        QMDpy[i] = mom.y();
        QMDpz[i] = mom.z();
        QMDx[i] = pos.x();
        QMDy[i] = pos.y();
        QMDz[i] = pos.z();
        QMDtime[i] = hit->GetGlobalTime();
        QMDpath[i] = hit->GetPath();
        QMDpid[i] = hit->GetPartID();
        QMDtr[i] = hit->GetTrackNo();
    }

    RecordPrimaries(*anEvent);
    tpc.Record(HCTE, LAMPSTPCSD::RawName, LAMPSTPCHit::CollectionName);
    smearedTPC.Record(HCTE, LAMPSTPCSD::SmearedRawName, LAMPSTPCSD::SmearedPadName);
    tree->Fill();
}

void AnalysisManager::TPCData::Record(G4HCofThisEvent* event, const char* rawName, const char* padName)
{
    auto* manager = G4SDManager::GetSDMpointer();
    const auto rawID = manager->GetCollectionID(rawName);
    const auto* raw = rawID < 0 ? nullptr :
        dynamic_cast<LAMPSTPCRawHitsCollection*>(event->GetHC(rawID));
    if (raw) {
        for (auto* hit : *raw->GetVector()) {
            const auto& pos = hit->GetPos();
            rawX.push_back(pos.x() / mm);
            rawY.push_back(pos.y() / mm);
            rawZ.push_back(pos.z() / mm);
            rawEdep.push_back(hit->GetEdep() / eV);
            rawSector.push_back(hit->GetSectorID());
            rawLayer.push_back(hit->GetLayerID());
            rawRow.push_back(hit->GetRowID());
            rawTrackID.push_back(hit->GetTrackNo());
            if (hit->GetNElectrons()) {
                rawSource.push_back(hit->GetSourceIndex());
                rawNElectrons.push_back(hit->GetNElectrons());
            }
        }
    }
    const auto id = manager->GetCollectionID(padName);
    const auto* pads = id < 0 ? nullptr :
        dynamic_cast<LAMPSTPCHitsCollection*>(event->GetHC(id));
    if (pads) {
        for (const auto* hit : *pads->GetVector()) {
            const auto pos = hit->GetPos();
            tpcX.push_back(pos.x() / mm);
            tpcY.push_back(pos.y() / mm);
            tpcSector.push_back(hit->GetSectorID());
            tpcLayer.push_back(hit->GetLayerID());
            tpcRow.push_back(hit->GetRowID());
            tpcZ.push_back(hit->GetZ() / mm);
            tpcEdep.push_back(hit->GetEdep() / eV);
            tpcNRaw.push_back(hit->GetNRawHits());
            if (hit->GetNElectrons()) {
                padNElectrons.push_back(hit->GetNElectrons());
                for (const auto& source : hit->GetContributions()) {
                    contributor.push_back(source.centroidIndex);
                    contributorN.push_back(source.electrons);
                    contributorZ.push_back(source.meanZ / mm);
                }
                for (const auto& [trackID, electrons] : hit->GetElectronOwners()) {
                    ownerTrackID.push_back(trackID);
                    ownerNElectrons.push_back(electrons);
                }
                ownerOffset.push_back(static_cast<int>(ownerTrackID.size()));
            }
        }
    }
}
