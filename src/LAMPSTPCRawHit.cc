#include "LAMPSTPCRawHit.hh"
#include "G4SystemOfUnits.hh"
#include "../include/LAMPSPadGeometry.hh"
#include "G4VVisManager.hh"
#include "G4Circle.hh"
#include "G4Colour.hh"
#include "G4VisAttributes.hh"
#include "G4ios.hh"
#include <iomanip>
#include <limits>
#include <stdexcept>

LAMPSTPCRawHit::LAMPSTPCRawHit()
	: segID_(0),gtime_(-100),ltime_(-100),trackNo_(0)
{}
G4Allocator<LAMPSTPCRawHit> LAMPSTPCRawHitAllocator;

void LAMPSTPCRawHit::SetPos(const G4ThreeVector& pos)
{
    pos_ = pos;
    const auto pad = FindLAMPSPad(pos.x()/mm, pos.y()/mm, pos.z()/mm);
    sectorID_ = pad.sector;
    layerID_ = pad.layer;
    rowID_ = pad.row;
    padID_ = pad.planeBin();
}

std::unique_ptr<LAMPSTPCRawHit> LAMPSTPCRawHit::Smear(
    const LAMPSParameterManager::TPCDiffusion& diffusion, std::mt19937_64& rng) const
{
    // One independent diffusion draw. Longitudinal diffusion
    // represents the error in Z reconstructed from the drift time.
    const double drift = std::abs(pos_.z() - diffusion.readoutZ * mm);
    const double scale = mm * std::sqrt(drift / cm);
    std::normal_distribution<double> normal;
    const double dx = normal(rng) * diffusion.transverse * scale;
    const double dy = normal(rng) * diffusion.transverse * scale;
    const double dz = normal(rng) * diffusion.longitudinal * scale;
    std::unique_ptr<LAMPSTPCRawHit> hit(new LAMPSTPCRawHit(*this));
    // Re-evaluate the pad address, including migration across gaps.
    hit->SetPos(pos_ + G4ThreeVector(dx, dy, dz));
    return hit;
}

std::unique_ptr<LAMPSTPCRawHit> LAMPSTPCRawHit::ScatterElectrons(
    const LAMPSParameterManager::TPCDiffusion& diffusion, std::mt19937_64& rng,
    G4int rawIndex, G4int centroidIndex, G4THitsCollection<LAMPSTPCRawHit>& electrons) const
{
    if (edep_ <= 0.) return nullptr;
    const double w = diffusion.wValue * eV;
    const double mean = edep_ / w;
    if (!std::isfinite(mean) || mean < 0. || mean > std::numeric_limits<G4int>::max())
        throw std::range_error("Invalid TPC electron yield");

    // Unbiased integer rounding preserves E[N] = Edep / W, even for short steps.
    G4int count = static_cast<G4int>(mean);
    if (std::bernoulli_distribution(mean - count)(rng)) ++count;
    if (!count) return nullptr;

    G4ThreeVector offsets;
    for (G4int i = 0; i < count; ++i) {
        auto electron = Smear(diffusion, rng);
        offsets += electron->pos_ - pos_;
        electron->sourceIndex_ = centroidIndex;
        electron->edep_ = w; // Equal charge per electron, expressed as equivalent energy.
        electrons.insert(electron.release());
    }
    // Include even electrons landing in gaps. Pad acceptance is applied later.
    std::unique_ptr<LAMPSTPCRawHit> centroid(new LAMPSTPCRawHit(*this));
    centroid->sourceIndex_ = rawIndex;
    centroid->nElectrons_ = count;
    centroid->SetPos(pos_ + offsets / count);
    return centroid;
}

void LAMPSTPCRawHit::Draw(){
	G4VVisManager *pVisManager= G4VVisManager::GetConcreteInstance();
	if(pVisManager){
		G4Circle circle(pos_);
		circle.SetScreenSize(3.0);
		circle.SetFillStyle(G4Circle::filled);
		G4Colour colour(125,0,125);
		G4VisAttributes attribs(colour);
		circle.SetVisAttributes(attribs);
		pVisManager->Draw(circle);
	}
}
void LAMPSTPCRawHit::Print(){}
