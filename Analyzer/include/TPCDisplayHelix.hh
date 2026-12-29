#pragma once
#include <vector>

namespace tpc_view {
/// A position in detector coordinates (mm) used to draw a track.
struct Point {
    double x, y, z;
};

/// Samples a helix by transverse arc length for the event display.
/// A preview fit updates only the displayed trajectory.
struct Helix {
    double cx, cy, radius, phi0, z0, pitch;
    int sense;
    Point At(double s) const;
    std::vector<double> Arcs(const std::vector<Point>& ordered) const;
    // Preview only. Leave the supplied seed intact on failure.
    bool FitForDisplay(const std::vector<Point>& ordered);
};
}
