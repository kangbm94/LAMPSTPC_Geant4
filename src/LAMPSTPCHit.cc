#include "LAMPSTPCHit.hh"

#include "G4SystemOfUnits.hh"
#include "../include/LAMPSPadGeometry.hh"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

LAMPSTPCHit::LAMPSTPCHit(const LAMPSTPCRawHit& first, G4double z, G4double edep, G4int count)
    : sectorID_(first.GetSectorID()), layerID_(first.GetLayerID()), rowID_(first.GetRowID()),
      padID_(first.GetPadID()), z_(z), edep_(edep), count_(count)
{}

G4ThreeVector LAMPSTPCHit::GetPos() const
{
    // Cache the area centroid of every clipped pad polygon, indexed by plane bin.
    using namespace lamps_pad;
    static const auto centers = [] {
        std::vector<Point> xy(1 + nPads);
        for (const auto& cell : table().cells) {
            double sum = 0., x = 0., y = 0.;
            auto a = cell.vertices.back();
            for (const auto& b : cell.vertices) {
                const double cross = a.x*b.y - b.x*a.y;
                sum += cross;
                x += cross * (a.x + b.x);
                y += cross * (a.y + b.y);
                a = b;
            }
            x /= 3*sum;
            y /= 3*sum;
            for (int sector = 1; sector <= nSectors; ++sector) {
                const auto d = axis[sector-1];
                for (int sign : {-1, 1}) {
                    xy[cell.address(sector, sign).planeBin()] =
                        globalXY({x,y}, d, sign);
                }
            }
        }
        return xy;
    }();
    const auto& p = centers.at(padID_);
    return {p.x * mm, p.y * mm, z_};
}

void LAMPSTPCHit::Cluster(const LAMPSTPCRawHitsCollection& raw, G4double zInterval,
                         LAMPSTPCHitsCollection& output, G4int minElectrons)
{
    if (!(zInterval > 0.) || !std::isfinite(zInterval))
        throw std::invalid_argument("TPCClusterZInterval must be finite and positive");

    // Keep the raw collection intact, including gap crossings and zero-deposit steps.
    std::vector<const LAMPSTPCRawHit*> hits;
    hits.reserve(raw.entries());
    for (const auto* hit : *raw.GetVector()) {
        if (hit->GetPadID() > 0 && hit->GetEdep() > 0. &&
            std::isfinite(hit->GetEdep()) && std::isfinite(hit->GetPos().z()))
            hits.push_back(hit);
    }
    std::sort(hits.begin(), hits.end(), [](const auto* a, const auto* b) {
        if (a->GetPadID() != b->GetPadID()) return a->GetPadID() < b->GetPadID();
        return a->GetPos().z() < b->GetPos().z();
    });

    // Anchor at the lowest remaining Z so chained neighbours cannot exceed the interval.
    for (std::size_t i = 0; i < hits.size();) {
        const auto* first = hits[i];
        const auto zMin = first->GetPos().z();
        G4double energy = 0., weightedZ = 0.;
        G4int count = 0;
        // Group the collected electrons by their source only after assigning
        // the pad and Z interval. A cloud can contribute to multiple groups.
        struct Share { G4int trackID = 0, electrons = 0; G4double sumZ = 0.; };
        std::map<G4int, Share> shares;
        do {
            const auto* hit = hits[i++];
            energy += hit->GetEdep();
            weightedZ += hit->GetEdep() * hit->GetPos().z();
            if (hit->GetSourceIndex() >= 0 && !hit->GetNElectrons()) {
                auto& share = shares[hit->GetSourceIndex()];
                share.trackID = hit->GetTrackNo();
                ++share.electrons;
                share.sumZ += hit->GetPos().z();
            }
            ++count;
        } while (i < hits.size() && hits[i]->GetPadID() == first->GetPadID() &&
                 hits[i]->GetPos().z() - zMin <= zInterval);
        // Apply the cut to the complete pad/Z group, including all contributing clouds.
        if (!shares.empty() && count < minElectrons) continue;
        auto* pad = new LAMPSTPCHit(*first, weightedZ / energy, energy, count);
        output.insert(pad);
        for (const auto& [index, share] : shares) {
            pad->contributions_.push_back({index, share.electrons, share.sumZ / share.electrons});
            // Several clouds from a single track can reach the same sample.
            pad->electronOwners_[share.trackID] += share.electrons;
        }
    }
}
