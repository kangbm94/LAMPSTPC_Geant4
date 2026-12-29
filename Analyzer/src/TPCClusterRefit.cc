#include "../include/TPCClusterRefit.hh"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <stdexcept>
#include <sstream>

namespace tpc_refit {
using Point = std::pair<double,int>; // signed 3D path and event-local cluster
bool TryFit(TPCHelixTrack& track, const std::vector<TPCHitCluster>& clusters,
            std::vector<Point>& points, const TPCFitOptions& fit, int omit=-1)
{
    // Unwrap the measured arc in its original order. A curling trajectory
    // may visit the same layer several times, including on the return arc.
    const double turn=2.*std::acos(-1.);
    const double scale=track.helix_r/std::cos(track.helix_dz);
    double path=0., previous=track.phi0;
    for (int index:track.clusterIndices) {
        const auto& c=clusters.at(index);
        const double angle=std::atan2(c.y-track.helix_cy,c.x-track.helix_cx);
        path+=track.sense*scale*std::remainder(angle-previous,turn);
        if (index!=omit) points.emplace_back(path,index);
        previous=angle;
    }
    // Removal preserves the original fit order, even near a turning point.
    if (omit<0) std::sort(points.begin(),points.end());
    TPCHelixTrack trial=track;
    trial.clusterIndices.clear();
    trial.edep=0.;
    previous=points.front().first;
    for (auto [s,index]:points) {
        // FitChi2 unwraps successive projections by the shortest angle.
        if (std::abs(s-previous)>=turn*scale/2.) return false;
        trial.clusterIndices.push_back(index);
        trial.edep+=clusters.at(index).edep;
        previous=s;
    }
    // The fitter defines phi0 and z0 at the first cluster projection.
    const double first=points.front().first;
    trial.phi0=track.phi0+track.sense*first/scale;
    trial.helix_z0=track.PositionAt(first).Z();
    if (!trial.FitChi2(clusters,fit)) return false;
    track=std::move(trial);
    return true;
}
}

std::string TPCClusterRefit::Metadata() const
{
    std::ostringstream settings;
    settings<<"propagationSearch="<<(assign ? "on" : "off")
            <<" badClusterRemoval="<<(removal.enabled ? "on" : "off")
            <<" maxClusterPull="<<std::setprecision(17)<<removal.maxPull;
    return settings.str();
}

std::string TPCClusterRefit::Description() const
{
    const auto& p=propagation;
    std::ostringstream description;
    if (removal.enabled)
        description<<"remove worst pull above "<<removal.maxPull<<", refit down to "<<minClusters<<" clusters";
    if (removal.enabled && assign) description<<", then ";
    if (assign) description<<"one pass, free clusters only, lowest score, extensionMM="<<p.extension
               <<" xyMM="<<p.xyTolerance<<" zMM="<<p.zTolerance;
    return description.str();
}

TPCClusterRefit::Stats TPCClusterRefit::Run(const std::vector<TPCHitCluster>& clusters,
                                           std::vector<TPCHelixTrack>& tracks) const
{
    Stats stats;
    std::vector<int> assigned(clusters.size(),-1);
    for (size_t i=0;i<tracks.size();++i)
        for (int c:tracks[i].clusterIndices) {
            if (assigned.at(c)>=0) throw std::logic_error("Repeated input cluster");
            assigned[c]=i;
        }
    std::vector<int> rejectedBy;
    if (removal.enabled) {
        if (!std::isfinite(removal.maxPull) || removal.maxPull<=0. || minClusters<3)
            throw std::invalid_argument("Invalid cluster removal settings");
        rejectedBy.assign(clusters.size(),-1);
        std::vector<double> xy(clusters.size()), z(clusters.size());
        for (size_t i=0;i<tracks.size();++i) {
            auto& track=tracks[i];
            while (track.fitted && track.clusterIndices.size()>size_t(minClusters)) {
                // Re-evaluate the residuals after each change. A single outlier
                // can displace the fit far enough to flag good neighbours.
                for (int c:track.clusterIndices) xy[c]=z[c]=0.;
                track.FillPulls(clusters,fit,xy,z);
                double worst=removal.maxPull;
                int omit=-1;
                for (int c:track.clusterIndices) {
                    const double pull=std::hypot(xy[c],z[c]);
                    if (pull>worst) { worst=pull; omit=c; }
                }
                if (omit<0) break;
                std::vector<tpc_refit::Point> retained;
                if (!tpc_refit::TryFit(track,clusters,retained,fit,omit)) {
                    ++stats.removalFailed;
                    break;
                }
                assigned[omit]=-1;
                rejectedBy[omit]=i;
                ++stats.removed;
            }
        }
    }
    if (!assign) return stats;
    struct Bid { int track=-1, count=0; double score=0., path=0.; };
    std::vector<Bid> best(clusters.size());
    // Freeze all proposals before fitting. Exact ties keep the lower index.
    for (size_t i=0;i<tracks.size();++i) {
        if (!tracks[i].fitted) continue;
        for (const auto& hit:propagation.Find(tracks[i],i,clusters,assigned)) {
            if (removal.enabled && rejectedBy[hit.cluster]==int(i)) continue;
            ++stats.proposals;
            auto& b=best[hit.cluster];
            if (++b.count==2) ++stats.contested;
            if (b.track<0 || hit.score<b.score) {
                b.track=i;
                b.score=hit.score;
                b.path=hit.prediction.path;
            }
        }
    }
    std::vector<std::vector<tpc_refit::Point>> additions(tracks.size());
    for (size_t i=0;i<best.size();++i)
        if (best[i].track>=0) additions[best[i].track].emplace_back(best[i].path,i);
    for (size_t i=0;i<tracks.size();++i) {
        const int n=additions[i].size();
        if (!n) continue;
        ++stats.attempts;
        if (tpc_refit::TryFit(tracks[i],clusters,additions[i],fit)) stats.added+=n;
        else ++stats.failed;
    }
    return stats;
}
