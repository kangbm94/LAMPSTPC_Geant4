#pragma once

// Load reconstruction and display code once per ROOT session so Cling keeps
// the viewer state and button callbacks alive across macro calls.
#include "TSystem.h"
#include "../../include/LAMPSPadGeometry.hh"

// Compiled programs link the common reconstruction and cluster views.
#ifdef ANALYZER_COMPILED
#include "TPCTruthIO.hh"
#include "../src/HitView.cc"
#else
// Reconstruction and ROOT I/O
#include "../src/TPCHitCluster.cc"
#include "../src/TPCHitClustering.cc"
#include "../src/TPCClusterStudy.cc"
#include "../src/TPCHelixTrack.cc"
#include "../src/TPCHoughTransform.cc"
#include "../src/TPCTrackFollowing.cc"
#include "../src/TPCPatternRecognition.cc"
#include "../src/TPCSecondarySearch.cc"
#include "../src/TPCResolution.cc"
#include "../src/TPCTrackFit.cc"
#include "../src/TPCHitPropagator.cc"
#include "../src/TPCClusterRefit.cc"
#include "../src/TPCOwnership.cc"
#include "../src/TPCKalmanFilter.cc"
#include "../src/TPCAnalysisManager.cc"

// Event views and interactive callbacks
#include "../src/ClusterInput.cc"
#include "../src/ClusterCharge.cc"
#include "../src/TPCDiffusion.cc"
#include "../src/ClusterInspector.cc"
#include "../src/ClusterOverview.cc"
#include "../src/HitView.cc"
#include "../src/TPCDisplayHelix.cc"
#include "../src/TPCDisplaySelection.cc"
#endif
#include "../src/TrackView.cc"
#include "../src/TrackRefitView.cc"
#include "../src/TrackPropagationView.cc"
