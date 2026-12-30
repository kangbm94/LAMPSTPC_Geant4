#include "../src/TPCHitPropagator.cc"
#include "../src/TPCHelixTrack.cc"
#include "../src/TPCResolution.cc"
#include "../src/TPCTrackFit.cc"
#include "../src/TPCClusterRefit.cc"
#include <iostream>

int ClusterRefitTest()
{
    // Two fitted segments cross a common search window. The second is closer.
    TPCHelixTrack t;
    t.fitted=true; t.sense=-1; t.helix_r=150.; t.phi0=-3.; t.helix_dz=.2;
    t.helix_cx=250.; t.helix_z0=-30.; t.length=100.; t.edep=6.;
    std::vector<TPCHitCluster> clusters;
    std::vector<TPCHelixTrack> tracks{t,t};
    auto append=[&](const TPCHelixTrack& h,double s) {
        auto point=h.PositionAt(s);
        TPCHitCluster c;
        c.x=point.X(); c.y=point.Y(); c.z=point.Z(); c.edep=1.;
        clusters.push_back(c);
        return int(clusters.size())-1;
    };
    tracks[0].helix_z0+=6.;
    for (auto& track:tracks)
        for (int j=0;j<6;++j) track.clusterIndices.push_back(append(track,20.*j));
    const int first=append(t,-15.);
    const int last=append(t,120.);
    clusters[last].x+=.1;
    const auto original=tracks;
    TPCClusterRefit pass;
    if (!pass.removal.enabled || pass.assign || pass.removal.maxPull!=4.) return 11;
    pass.removal.enabled=false;
    pass.assign=true;
    const auto stats=pass.Run(clusters,tracks);
    const auto& fit=tracks[1];
    if (stats.attempts!=1 || stats.added!=2 || stats.contested!=2 || stats.failed ||
        tracks[0].clusterIndices!=original[0].clusterIndices || fit.clusterIndices.front()!=first ||
        fit.clusterIndices.back()!=last || !fit.fitted || fit.edep!=8. || fit.ndf!=11 ||
        std::abs(fit.length-135.)>1. || fit.dEdx<=0. ||
        fit.dEdx!=fit.TruncatedDEdx(clusters)) return 1;
    if (pass.Run(clusters,tracks).attempts) return 2;
    // A gap over half a turn cannot be unwrapped by the fit. Keep the input.
    clusters.resize(12);
    tracks=original;
    pass.propagation.extension=600.;
    append(t,650.);
    const auto rejected=pass.Run(clusters,tracks);
    if (rejected.failed!=1 || rejected.added || !tracks[1].fitted ||
        tracks[1].clusterIndices!=original[1].clusterIndices || tracks[1].edep!=t.edep) return 3;

    // A point inside the broad propagation window is an outlier on track 0
    // and belongs on track 1. Both tracks retain their original indices.
    tracks=original;
    clusters.resize(12);
    const int stray=append(t,50.);
    tracks[0].clusterIndices.insert(tracks[0].clusterIndices.begin()+3,stray);
    tracks[0].edep+=1.;
    const auto dirty=tracks;
    pass.propagation.extension=400.;
    pass.fit.adaptive=false;
    pass.assign=false;
    if (pass.Run(clusters,tracks).removed || tracks[0].clusterIndices.size()!=7) return 4;
    pass.removal.enabled=true;
    const auto clean=pass.Run(clusters,tracks);
    if (clean.removed!=1 || clean.added || clean.removalFailed ||
        tracks[0].clusterIndices!=original[0].clusterIndices || tracks[0].edep!=6. ||
        tracks[0].ndf!=7 || tracks[1].clusterIndices!=original[1].clusterIndices) return 5;
    tracks=dirty;
    pass.assign=true;
    const auto transfer=pass.Run(clusters,tracks);
    if (transfer.removed!=1 || transfer.added!=1 || transfer.proposals!=1 ||
        tracks[1].clusterIndices.at(3)!=stray || tracks[1].edep!=7.) return 6;
    // No return to the rejecting track, even when no other track bids.
    tracks={dirty[0],dirty[1]};
    tracks[1].fitted=false;
    if (pass.Run(clusters,tracks).added || tracks[0].clusterIndices.size()!=6) return 7;
    tracks=dirty;
    pass.assign=false;
    pass.removal.maxPull=7.;
    if (pass.Run(clusters,tracks).removed) return 8;
    pass.removal.maxPull=4.;
    pass.minClusters=7;
    if (pass.Run(clusters,tracks).removed) return 9;
    // Removing a point that bridges a gap larger than half a turn must roll back.
    pass.minClusters=6;
    clusters.clear();
    tracks={t};
    for (double s:{0.,20.,40.,300.,560.,580.,600.})
        tracks[0].clusterIndices.push_back(append(t,s));
    clusters[3].z+=9.;
    const auto rollback=pass.Run(clusters,tracks);
    if (rollback.removalFailed!=1 || rollback.removed || tracks[0].clusterIndices.size()!=7 ||
        !tracks[0].fitted) return 10;
    return 0;
}
