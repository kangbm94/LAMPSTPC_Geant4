#ifndef LAMPSTPCRawHit_h
#define LAMPSTPCRawHit_h
#include "LAMPSParameterManager.hh"
#include <memory>
#include <random>
#include "G4VHit.hh"
#include "G4THitsCollection.hh"
#include "G4Allocator.hh"
#include "G4ThreeVector.hh"

class LAMPSTPCRawHit : public G4VHit
{
	public:
		LAMPSTPCRawHit();
		~LAMPSTPCRawHit(){};
	private:
		LAMPSTPCRawHit(const LAMPSTPCRawHit&) = default;
		const LAMPSTPCRawHit& operator=(const LAMPSTPCRawHit&);
	public:
		G4int operator==(const LAMPSTPCRawHit&) const;
		inline void *operator new(size_t);
		inline void operator delete(void *aHit);
		virtual void Draw();
		virtual void Print();
	private:
		G4int pass_ = 0;
		G4int partID_ = 0;
		G4int segID_;
		G4int sectorID_ = -1;
		G4int layerID_ = -1;
		G4int rowID_ = 0;
		G4int padID_ = -1;
		G4double edep_ = 0.;
		// Centroids reference the original raw step. Electrons reference their centroid.
		G4int sourceIndex_ = -1;
		G4int nElectrons_ = 0;
		G4double gtime_;
		G4double ltime_;
		G4double velocity_ = 0;
		G4double path_ = 0;
		G4double eng_ = 0;
		G4ThreeVector pos_;
		G4ThreeVector mom_;
		G4int trackNo_;
		G4int nev_ = 0;
	public:
		void SetPass(void){pass_=1;}
		void SetSegmentID( G4int id){segID_=id;}
		void SetGlobalTime(G4double time){gtime_=time;}
		void SetLocalTime(G4double time){ltime_=time;}
		void SetVelocity(G4double vel){ velocity_=vel;}
		void SetPath(G4double path){path_=path;}
		void SetEng(G4double eng){eng_=eng;}
		std::unique_ptr<LAMPSTPCRawHit> Smear(
		    const LAMPSParameterManager::TPCDiffusion& diffusion, std::mt19937_64& rng) const;
		std::unique_ptr<LAMPSTPCRawHit> ScatterElectrons(
		    const LAMPSParameterManager::TPCDiffusion& diffusion, std::mt19937_64& rng,
		    G4int rawIndex, G4int centroidIndex, G4THitsCollection<LAMPSTPCRawHit>& electrons) const;
		G4int GetSourceIndex() const { return sourceIndex_; }
		G4int GetNElectrons() const { return nElectrons_; }
		void SetPos(const G4ThreeVector& pos);
		void SetEdep(G4double energy) { edep_ = energy; }
		void SetMom(const G4ThreeVector& mom) {mom_=mom;}
		void SetTrackNo(G4int trackNo){trackNo_=trackNo;}
		void SetEvtNo(G4int nev){nev_=nev;}
		void SetPartID(G4int partID){partID_=partID;}

		G4int GetPass(void){return pass_;}
		G4int GetSegmentID(void ){return segID_;}
		G4int GetTrackNo() const { return trackNo_; }
		G4int GetEvtNo(void){return nev_;}
		G4double GetGlobalTime(void){return gtime_;}
		G4double GetLocalTime(void){return ltime_;}
		G4double GetVelocity(void){ return velocity_;}
		const G4ThreeVector& GetPos() const { return pos_; }
		// The lookup calls a section a sector. Rows are signed and never zero on a pad.
		G4int GetSectorID() const { return sectorID_; }
		G4int GetSectionID() const { return sectorID_; }
		G4int GetLayerID() const { return layerID_; }
		G4int GetRowID() const { return rowID_; }
		G4int GetPadID() const { return padID_; } // One-based plane bin, -1 in a gap
		G4double GetEdep() const { return edep_; } // Geant4 energy units
		G4ThreeVector GetMom(void) {return mom_;}
		G4double GetPath(void){return path_;}
		G4double GetEng(void){return eng_;}
		G4double GetPartID(void){return partID_;}

};

typedef G4THitsCollection<LAMPSTPCRawHit> LAMPSTPCRawHitsCollection;
extern G4Allocator<LAMPSTPCRawHit> LAMPSTPCRawHitAllocator;
inline void * LAMPSTPCRawHit::operator new(size_t)
{
	return static_cast<void*> (LAMPSTPCRawHitAllocator.MallocSingle());
}

inline void LAMPSTPCRawHit::operator delete(void* aHit)
{
	LAMPSTPCRawHitAllocator.FreeSingle(static_cast<LAMPSTPCRawHit*>(aHit));
}
#endif
