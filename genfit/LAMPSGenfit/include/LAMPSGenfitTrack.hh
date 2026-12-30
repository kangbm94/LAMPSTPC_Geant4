#pragma once

#include "LAMPSGenfitHit.hh"
#include <vector>

namespace genfit { class Track; }

// Positions and signed 3D lengths are in mm, momenta in GeV/c.
// Keep the GenfitManager alive for fitting and propagation on its owning thread.
class LAMPSGenfitTrack {
public:
    struct State {
        TVector3 position, momentum;
    };

    LAMPSGenfitTrack(const State& seed, int pdg);
    ~LAMPSGenfitTrack();
    LAMPSGenfitTrack(LAMPSGenfitTrack&&) noexcept;
    LAMPSGenfitTrack& operator=(LAMPSGenfitTrack&&) noexcept;

    // Append in flight order, or insert before an existing measurement.
    // Any change invalidates the fit. Call Fit again before extrapolating.
    void AddHit(const LAMPSGenfitHit& hit);
    void InsertHit(std::size_t before, const LAMPSGenfitHit& hit);
    const std::vector<LAMPSGenfitHit>& Hits() const { return hits_; }
    int Pdg() const { return pdg_; }
    bool Fit();
    bool IsFitted() const { return bool(track_); }
    double Chi2() const;
    double Ndf() const;
    // First fitted measurement is the default origin. -1 selects the last.
    State ExtrapolateBy(double lengthMM, int from = 0) const;
    // Closest approach to the z axis from the first measurement, with z unconstrained.
    State ExtrapolateToBeamAxis() const;
    // Local 3D point of closest approach, starting at the closest fitted hit.
    State ExtrapolateToPoint(const TVector3& approximateMM) const;

private:
    const genfit::Track& Fitted() const;
    State seed_;
    int pdg_;
    std::vector<LAMPSGenfitHit> hits_;
    std::unique_ptr<genfit::Track> track_;
};
