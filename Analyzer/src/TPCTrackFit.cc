#include "../include/TPCAnalysisManager.hh"
#include "Math/Functor.h"
#include "Minuit2/Minuit2Minimizer.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace {
// Use a local tangent and signed curvature to keep the fit well conditioned
// even for shallow arcs with a centre far outside the detector.
struct HelixResiduals {
    const std::vector<TPCHitCluster>& clusters;
    const std::vector<int>& indices;

    std::vector<TPCResolution> sigmas;

    // Freeze all sigmas during one minimization. Compare successive models
    // using the largest fractional change of either width on any cluster.
    double Update(const TPCHelixTrack& track, double readoutZ)
    {
        double change = 0.;
        for (size_t j=0; j<indices.size(); ++j) {
            const auto next = track.Resolution(clusters[indices[j]],readoutZ);
            if (j<sigmas.size()) {
                change = std::max({change,std::abs(next.sigmaXY/sigmas[j].sigmaXY-1.),
                                   std::abs(next.sigmaZ/sigmas[j].sigmaZ-1.)});
                sigmas[j] = next;
            } else sigmas.push_back(next);
        }
        return change;
    }

    struct Pulls {
        std::vector<double>& xy;
        std::vector<double>& z;
        double scale;
        void Set(int i, double x, double y) const
        {
            xy.at(i) = x/scale;
            z.at(i) = y/scale;
        }
    };

    double SumSquares(const double* par, double* span = nullptr, const Pulls* pulls = nullptr) const
    {
        if (span) *span = 0.;
        const auto& origin = clusters[indices.front()];
        const double offset = par[0], theta = par[1], k = par[2], z0 = par[3], slope = par[4];
        const double tx = std::cos(theta), ty = std::sin(theta);
        const double turn = 2.*std::acos(-1.);
        double sum = 0., previous = 0., arc = 0.;
        constexpr double invalid = 1.e30;
        for (size_t j=0; j<indices.size(); ++j) {
            const auto& p = clusters[indices[j]];
            const double dx = p.x-origin.x, dy = p.y-origin.y;
            // Tangent and left normal coordinates at the first XY projection.
            const double x = tx*dx + ty*dy;
            const double y = tx*dy - ty*dx - offset;
            const double rho = std::hypot(k*x,1.-k*y); // distance to centre / radius
            if (!(rho > 1.e-10)) return invalid;
            const double angle = std::atan2(k*x,1.-k*y);
            if (k == 0.) arc = x;
            else arc += std::remainder(angle-previous,turn)/k;
            previous = angle;
            // Signed normal displacement (1-rho)/k, rationalized for k near zero.
            const double normal = (2.*y-k*(x*x+y*y))/(1.+rho);
            const double dz = z0+slope*arc-p.z;

            // These are the two residuals measured by TPCPositionResolution.
            // The Z width already includes the effect of the XY projection.
            if (!sigmas.empty()) {
                const double a = normal/sigmas[j].sigmaXY, b = dz/sigmas[j].sigmaZ;
                // Measured minus fitted, positive XY points away from the circle centre.
                if (pulls) pulls->Set(indices[j],k>0. ? -a : a,-b);
                sum += a*a+b*b;
                continue;
            }

            // Profile the unknown position along this turn of the helix.
            // Starting at the XY projection, solve (H-P) dot H' = 0 in 3D.
            double delta = 0.;
            for (int step = 0; ; ++step) {
                const double u = k*delta;
                const double gradient = rho*(k == 0. ? delta : std::sin(u)/k)
                                      + slope*(dz+slope*delta);
                const double hessian = rho*std::cos(u) + slope*slope;
                if (!(hessian > 0.) || std::abs(u) > turn/2. || step == 12) return invalid;
                const double correction = gradient/hessian;
                delta -= correction;
                if (std::abs(correction) < 1.e-8) break;
            }
            const double chord = k == 0. ? delta : 2.*std::sin(0.5*k*delta)/k;
            const double z = dz+slope*delta;
            if (pulls) {
                // For an isotropic 3D fit, project the closest-point residual
                // on the outward radial and upward normals to the helix.
                const double radial = (k>0. ? -normal : normal)-.5*rho*std::abs(k)*chord*chord;
                pulls->Set(indices[j],radial,-z*std::hypot(1.,slope));
            }
            sum += normal*normal + rho*chord*chord + z*z;
        }
        if (span) *span = arc;
        return std::isfinite(sum) ? sum : invalid;
    }
};

std::array<double,5> LocalParameters(const TPCHelixTrack& t, const TPCHitCluster& first)
{
    const double dx = first.x-t.helix_cx, dy = first.y-t.helix_cy;
    return {t.sense*(std::hypot(dx,dy)-t.helix_r),
            std::atan2(dy,dx)+t.sense*std::acos(-1.)/2., t.sense/t.helix_r,
            t.helix_z0, std::tan(t.helix_dz)};
}
}

// Evaluate the saved helix without minimizing again. This also handles unchanged
// tracks in RefitTPC when the input file predates the diagnostic branches.
void TPCHelixTrack::FillPulls(const std::vector<TPCHitCluster>& clusters,
                              const TPCFitOptions& options,
                              std::vector<double>& xy, std::vector<double>& z) const
{
    if (!fitted || clusterIndices.empty()) return;
    HelixResiduals residuals{clusters,clusterIndices,{}};
    if (options.adaptive) residuals.Update(*this,options.readoutZ);
    const auto par = LocalParameters(*this,clusters.at(clusterIndices.front()));
    const HelixResiduals::Pulls pulls{xy,z,options.resolution};
    residuals.SumSquares(par.data(),nullptr,&pulls);
}

bool TPCHelixTrack::FitChi2(const std::vector<TPCHitCluster>& clusters, const TPCFitOptions& options)
{
    kalman = {};
    genfitCharge = 0;
    genfitP = TPCKalmanResult::missing;
    fitted = fitConverged = false;
    fitIterations = 0;
    const double resolution = options.resolution;
    ndf = 0;
    seedChi2 = chi2 = std::numeric_limits<double>::quiet_NaN();
    if (clusterIndices.size() < 3 || !(resolution > 0.) ||
        !std::isfinite(resolution) || !std::isfinite(options.readoutZ) ||
        !(helix_r > 0.) || !std::isfinite(helix_r) || (sense != 1 && sense != -1)) return false;
    for (int i : clusterIndices)
        if (i < 0 || static_cast<std::size_t>(i) >= clusters.size()) return false;

    const auto& first = clusters[clusterIndices.front()];
    const double pi = std::acos(-1.);
    const auto initial = LocalParameters(*this,first);
    HelixResiduals residuals{clusters,clusterIndices,{}};
    if (options.adaptive) residuals.Update(*this,options.readoutZ);
    const double variance = resolution*resolution;
    if (!(variance > 0.) || !std::isfinite(variance)) return false;

    // Work on a candidate so an invalid pass never replaces the seed.
    TPCHelixTrack candidate;
    auto current = initial;
    constexpr int maxPasses = 6;
    constexpr double tolerance = 1.e-3;
    for (int pass=1; pass<=maxPasses; ++pass) {
        double span = 0.;
        const double before = residuals.SumSquares(current.data(),&span);
        if (!(span > 1.e-6) || !std::isfinite(before/variance)) return false;

        // The common scale cancels in minimization. Each worker owns its Minuit.
        ROOT::Math::Functor objective([&](const double* p) { return residuals.SumSquares(p); },5);
        ROOT::Minuit2::Minuit2Minimizer fit(ROOT::Minuit2::kMigrad);
        fit.SetFunction(objective);
        // A restart can already be at the minimum to numerical precision.
        // Use a chi-square tolerance for adaptive passes and keep the old
        // mm^2 tolerance for the constant-distance objective.
        fit.SetTolerance(options.adaptive ? 1.e-2 : 1.e-5);
        fit.SetMaxFunctionCalls(2000);
        fit.SetVariable(0,"offset",current[0],1.);
        fit.SetVariable(1,"theta",current[1],1./span);
        fit.SetVariable(2,"curvature",current[2],2./(span*span));
        fit.SetVariable(3,"z0",current[3],1.);
        fit.SetVariable(4,"slope",current[4],1./span);
        if (!fit.Minimize() || fit.Status() != 0) return false;

        const double* p = fit.X();
        const double after = residuals.SumSquares(p,&span);
        const double k = p[2], path = span*std::hypot(1.,p[4]);
        if (!(after <= before+1.e-10) || !(std::abs(k) > 1.e-12) ||
            !(path > 1.e-6) || !std::isfinite(path) || !(1.+p[0]*k > 0.) ||
            !std::isfinite(after/variance)) return false;

        candidate.sense = k > 0. ? 1 : -1;
        candidate.helix_cx = first.x-std::sin(p[1])*(p[0]+1./k);
        candidate.helix_cy = first.y+std::cos(p[1])*(p[0]+1./k);
        candidate.helix_r = std::abs(1./k);
        candidate.phi0 = std::remainder(p[1]-candidate.sense*pi/2.,2.*pi);
        candidate.helix_z0 = p[3];
        candidate.helix_dz = std::atan(p[4]);
        candidate.length = path;
        std::copy_n(p,5,current.begin());
        candidate.fitIterations = pass;
        candidate.fitConverged = !options.adaptive ||
            residuals.Update(candidate,options.readoutZ) < tolerance;
        if (candidate.fitConverged) break;
    }

    // Evaluate both statistics with the same final per-cluster uncertainties.
    const double finalChi2 = residuals.SumSquares(current.data())/variance;
    const double initialChi2 = residuals.SumSquares(initial.data())/variance;
    if (!std::isfinite(finalChi2) || !std::isfinite(initialChi2)) return false;
    sense = candidate.sense;
    helix_cx = candidate.helix_cx;
    helix_cy = candidate.helix_cy;
    helix_r = candidate.helix_r;
    phi0 = candidate.phi0;
    helix_z0 = candidate.helix_z0;
    helix_dz = candidate.helix_dz;
    length = candidate.length;
    fitIterations = candidate.fitIterations;
    fitConverged = candidate.fitConverged;
    dEdx = TruncatedDEdx(clusters);
    seedChi2 = initialChi2;
    chi2 = finalChi2;
    ndf = 2*static_cast<int>(clusterIndices.size())-5;
    fitted = true;
    return true;
}

void TPCTrackFit::Run(const std::vector<TPCHitCluster>& clusters,
                      std::vector<TPCHelixTrack>& tracks) const
{
    for (auto& track : tracks) track.FitChi2(clusters,*this);
}
