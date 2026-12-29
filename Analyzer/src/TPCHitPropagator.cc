#include "../include/TPCHitPropagator.hh"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
// A point at a given azimuth about the helix centre repeats once per turn.
// Use the signed 3D path to distinguish the turns, including across +/- pi.
struct HelixSpan {
    const TPCHelixTrack& t;
    double start, end, scale, period;

    HelixSpan(const TPCHelixTrack& track, double extension)
        : t(track), start(-extension), end(t.length+extension),
          scale(t.helix_r/std::cos(t.helix_dz)), period(2.*std::acos(-1.)*scale)
    {
        if (!t.fitted || (t.sense!=1 && t.sense!=-1) || !(t.helix_r>0.) ||
            !(std::abs(t.helix_dz)<std::acos(-1.)/2.) || !(t.length>0.) ||
            !(extension>=0.) || !std::isfinite(end) || !std::isfinite(period) ||
            !std::isfinite(t.PositionAt(0.).Mag2()))
            throw std::invalid_argument("Expected a finite fitted helix and nonnegative extension");
    }

    double Base(double phi) const {
        return t.sense*scale*std::remainder(phi-t.phi0,2.*std::acos(-1.));
    }
    TPCHitPropagator::Crossing At(double s) const {
        return {s,t.PositionAt(s),t.DirectionAt(s)};
    }
};
}

std::vector<TPCHitPropagator::Crossing>
TPCHitPropagator::Crossings(const TPCHelixTrack& track, double radius) const
{
    const HelixSpan span(track,extension);
    if (!(radius>0.) || !std::isfinite(radius)) throw std::invalid_argument("Invalid cylinder radius");
    const double d=std::hypot(track.helix_cx,track.helix_cy), r=track.helix_r;
    if (d==0. || radius<std::abs(d-r) || radius>d+r) return {};

    // Half-angle form is stable even for shallow arcs with large fitted radii.
    const double h=std::clamp((radius-(d-r))*(radius+(d-r))/(4.*d*r),0.,1.);
    const double alpha=2.*std::asin(std::sqrt(h));
    const double axis=std::atan2(-track.helix_cy,-track.helix_cx);
    std::vector<Crossing> result;
    for (int side:{-1,1}) {
        const double base=span.Base(axis+side*alpha);
        const double first=base+std::ceil((span.start-base-1.e-8)/span.period)*span.period;
        for (double s=first; s<=span.end+1.e-8; s+=span.period) {
            result.push_back(span.At(s));
            if (s+span.period<=s) throw std::range_error("Unresolvable helix period");
        }
        if (h==0. || h==1.) break; // tangent
    }
    std::sort(result.begin(),result.end(),[](const Crossing& a,const Crossing& b){return a.path<b.path;});
    return result;
}

std::vector<TPCHitPropagator::Match>
TPCHitPropagator::Find(const TPCHelixTrack& track, int trackIndex,
                       const std::vector<TPCHitCluster>& clusters,
                       const std::vector<int>& clusterTrack, bool includeAssigned) const
{
    const HelixSpan span(track,extension);
    if (trackIndex<0 || clusters.size()!=clusterTrack.size() ||
        !(xyTolerance>0.) || !(zTolerance>0.) || !std::isfinite(xyTolerance+zTolerance))
        throw std::invalid_argument("Invalid propagation input or matching tolerances");
    std::vector<Match> matches;
    const double slope=std::sin(track.helix_dz);
    for (size_t i=0;i<clusters.size();++i) {
        const int other=clusterTrack[i];
        if (other==trackIndex || (other>=0 && !includeAssigned)) continue;
        const auto& c=clusters[i];
        // A centroid can lie outside the turning radius. Use its transverse
        // projection onto the circle rather than forcing a cylinder crossing.
        const double dx=c.x-track.helix_cx, dy=c.y-track.helix_cy;
        const double rho=std::hypot(dx,dy), dr=std::abs(rho-track.helix_r);
        if (!(rho>0.) || !(dr<=xyTolerance) || !std::isfinite(c.z)) continue;
        const double base=span.Base(std::atan2(dy,dx));
        const double first=std::ceil((span.start-base-1.e-8)/span.period);
        const double last=std::floor((span.end-base+1.e-8)/span.period);
        if (first>last) continue;
        // Choose the winding closest in Z. For a flat circle prefer the
        // crossing nearest the middle of the fitted arc.
        const double target=slope==0. ? track.length/2. : (c.z-track.helix_z0)/slope;
        const double turn=std::clamp(std::round((target-base)/span.period),first,last);
        auto prediction=span.At(base+turn*span.period);
        const double dz=c.z-prediction.position.Z();
        const double score=std::hypot(dr/xyTolerance,dz/zTolerance);
        if (score<=1.) matches.push_back({int(i),other,prediction,dr,dz,score});
    }
    std::stable_sort(matches.begin(),matches.end(),[](const Match& a,const Match& b){
        return a.prediction.path<b.prediction.path;
    });
    return matches;
}
