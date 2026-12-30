#include "../include/TPCHelixTrack.hh"
#include "../../include/LAMPSPadGeometry.hh"
#include <algorithm>
#include <cmath>

double TPCHelixTrack::TruncatedDEdx(const std::vector<TPCHitCluster>& clusters) const
{
    struct Sample { double energy, path, loss; };
    std::vector<Sample> samples;
    samples.reserve(clusterIndices.size());
    const double transverse = std::abs(std::cos(helix_dz));
    for (int index : clusterIndices) {
        const auto& c = clusters.at(index);
        // Local tangent projected onto the radial normal of the sensitive layer.
        // A merged sector-boundary cluster represents one crossing.
        const double projection = transverse*std::cos(Incidence(c));
        if (!(projection > 1.e-12) || !(c.edep > 0.) || !std::isfinite(c.edep)) continue;
        const double path = lamps_pad::padLength/projection;
        samples.push_back({c.edep,path,c.edep/path});
    }
    if (samples.empty()) return 0.; // unavailable to PID
    std::sort(samples.begin(),samples.end(),[](const Sample& a,const Sample& b) {
        return a.loss < b.loss;
    });
    const auto keep = std::max<std::size_t>(1,4*samples.size()/5);
    double energy = 0., path = 0.;
    for (std::size_t i=0;i<keep;++i) {
        energy += samples[i].energy;
        path += samples[i].path;
    }
    return energy/path;
}

bool TPCHelixTrack::Initialize(const std::vector<TPCHitCluster>& clusters)
{
    kalman = {};
    genfitCharge = 0;
    genfitP = TPCKalmanResult::missing;
    fitted = fitConverged = false;
    fitIterations = 0;
    ndf = 0;
    seedChi2 = chi2 = std::numeric_limits<double>::quiet_NaN();
    const int n = static_cast<int>(clusterIndices.size());
    if (n < 3) return false;
    const auto point = [&](int i) -> const TPCHitCluster& { return clusters.at(clusterIndices[i]); };
    // Three separated groups reduce sensitivity to individual pad coordinates.
    // Average the circle equation x^2+y^2 = 2*cx*x + 2*cy*y + constant.
    // Averaging the squared radii avoids pulling the anchors inside the circle.
    struct Anchor { double x, y, r2; };
    const int width = std::max(1, n/5);
    auto anchor = [&](int start) {
        Anchor a{};
        for (int i = start; i < start+width; ++i) {
            a.x += point(i).x/width;
            a.y += point(i).y/width;
            a.r2 += (point(i).x*point(i).x + point(i).y*point(i).y)/width;
        }
        return a;
    };
    const auto a = anchor(0), b = anchor((n-width)/2), c = anchor(n-width);
    const double ux = b.x-a.x, uy = b.y-a.y, vx = c.x-a.x, vy = c.y-a.y;
    const double det = 2.*(ux*vy-uy*vx);
    const double v2 = vx*vx+vy*vy;
    if (v2 < 1.e-12 || std::abs(det) < 1.e-9*v2) return false;
    helix_cx = ((b.r2-a.r2)*vy-(c.r2-a.r2)*uy)/det;
    helix_cy = ((c.r2-a.r2)*ux-(b.r2-a.r2)*vx)/det;
    helix_r = 0.;
    edep = 0.;
    for (int i = 0; i < n; ++i) {
        helix_r += std::hypot(point(i).x-helix_cx, point(i).y-helix_cy)/n;
        edep += point(i).edep;
    }
    if (!(helix_r > 0.) || !std::isfinite(helix_r)) return false;

    // Unwrap the azimuth and initialize z(s) = z0 + s*tan(dz), where s
    // increases along the transverse arc starting at the first cluster.
    const auto angle = [&](int i) {
        return std::atan2(point(i).y-helix_cy, point(i).x-helix_cx);
    };
    phi0 = angle(0);
    std::vector<double> s(n);
    for (int i = 1; i < n; ++i)
        s[i] = s[i-1] + helix_r*std::remainder(angle(i)-angle(i-1), 2.*std::acos(-1.));
    sense = s.back() < 0. ? -1 : 1;
    double sumS = 0., sumZ = 0., sumSS = 0., sumSZ = 0.;
    for (int i = 0; i < n; ++i) {
        s[i] *= sense;
        sumS += s[i];
        sumZ += point(i).z;
        sumSS += s[i]*s[i];
        sumSZ += s[i]*point(i).z;
    }
    const double denom = n*sumSS-sumS*sumS;
    if (denom <= 1.e-9 || s.back() <= 1.e-6) return false;
    const double slope = (n*sumSZ-sumS*sumZ)/denom;
    helix_z0 = (sumZ-slope*sumS)/n;
    helix_dz = std::atan(slope);
    length = s.back()*std::hypot(1.,slope);
    dEdx = TruncatedDEdx(clusters);
    double sum2 = 0.;
    for (int i = 0; i < n; ++i) {
        const auto& p = point(i);
        const double dr = std::hypot(p.x-helix_cx,p.y-helix_cy)-helix_r;
        const double dz = p.z-helix_z0-slope*s[i];
        sum2 += dr*dr+dz*dz;
    }
    seedRms = std::sqrt(sum2/n);
    return std::isfinite(seedRms) && std::isfinite(dEdx) && std::isfinite(length);
}
