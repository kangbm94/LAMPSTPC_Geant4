#pragma once

#include "TPCHelixTrack.hh"
#include "TLorentzVector.h"
#include "TVector3.h"
#include <vector>

// All distances are in mm, momenta in GeV/c and masses in GeV/c^2.
namespace xi_reco {
constexpr double protonMass = 0.938272088;
constexpr double pionMass = 0.1395701;
constexpr double lambdaMass = 1.115683;
constexpr double xiMass = 1.32171;
constexpr double forwardAllowance = 15.; // mm from first fitted projection

/// Selection thresholds for particle identification, vertex separation and invariant mass.
struct Cuts {
    double maxDca = 10.;
    double lambdaWindow = 0.015;
    double xiWindow = 0.025;
    double pidAmbiguity = 0.25; // maximum difference in absolute log residuals
    double pidScale = tpc_p20::defaultDEdxScale;     // measured dE/dx relative to the P20 mean
    double baryonSearch = 100.; // mm along the measured arc, 0 disables the retry
};

/// Pion or proton hypothesis from momentum and dE/dx. Ambiguous or missing
/// measurements allow both masses. The helix supplies the charge sign.
enum class PID { Unavailable=0, Pion=1, Proton=2, Ambiguous=3 };
PID Identify(double momentum, double dEdxEVPerMM, const Cuts& cuts = {});

/// Closest approach of two trajectories, with their path parameters, separation and vertex estimate.
struct Vertex {
    double s, t, dca;
    TVector3 position;
};

/// A Lambda hypothesis or a Xi cascade built by adding a bachelor pion.
/// Daughter indices refer to tracks in the input event.
struct Candidate {
    int pdg, baryon, pion, bachelor;
    Vertex lambdaVertex, xiVertex;
    TLorentzVector lambda, xi;
    int lambdaIndex;
};

Vertex CascadeVertex(const Candidate& lambda, const TPCHelixTrack& bachelor);

/// A Xi and anti-Xi candidate with no shared daughters and their combined four-momentum.
struct Pair {
    int xiIndex, antiXiIndex;
    TLorentzVector momentum;
};

/// Per-track particle hypotheses and all selected Lambda, Xi and pair candidates in one event.
struct Result {
    std::vector<PID> pid; // indexed by the original TPCTracking index
    std::vector<Candidate> lambdas, cascades;
    std::vector<Pair> pairs;
};

Result Reconstruct(const std::vector<TPCHelixTrack>& tracks, double bz, const Cuts& cuts = {});
}
