#include "../include/TPCHelixTrack.hh"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

// Acute angle in radians between the XY track tangent and the radial layer
// normal. Evaluate both at the projection onto the current fitted circle.
double TPCHelixTrack::Incidence(const TPCHitCluster& c) const
{
    const double phi = std::atan2(c.y-helix_cy,c.x-helix_cx);
    const double u = std::cos(phi), v = std::sin(phi);
    const double x = helix_cx+helix_r*u, y = helix_cy+helix_r*v;
    return std::atan2(std::abs(x*u+y*v),std::abs(y*u-x*v));
}

TPCResolution TPCHelixTrack::Resolution(const TPCHitCluster& c, double readoutZ) const
{
    // geometryV1: mixed proton/pion electron-mode sample. Fit the variances in
    // mm^2 to the joint bins of TPCPositionResolution, weighting fractional
    // variance errors by the bin population. Drift already includes diffusion.
    const double degree = std::acos(-1.)/180.;
    const double a = std::min(Incidence(c),45.*degree);
    const double b = std::min(std::abs(helix_dz),75.*degree);
    const double d = std::min(std::abs(c.z-readoutZ)/1000.,1.2); // metres
    const double u = std::tan(a)*std::tan(a);
    const double v = std::tan(b)*std::tan(b);
    const double w = std::sin(b)*std::sin(b);
    const double xy2 = 0.033899263 + 0.480398834*std::exp(-d/0.28) + 0.047626262*d*d
                     - 0.022000648*w + u*(0.368001674 + 0.275451983*u);
    const double z2 = 0.019753608 + 0.122778075*d + 0.330819014*u
                    + v*(1.448372959 - 0.805143368*w);
    return {std::sqrt(xy2),std::sqrt(z2)};
}

std::string TPCFitOptions::Metadata() const
{
    std::ostringstream out;
    out << std::setprecision(17);
    if (adaptive) out << "fitResolutionModel=geometryV1 fitResolutionScale=" << resolution
                      << " fitReadoutZMM=" << readoutZ;
    else out << "fitResolutionModel=constant fitResolutionMM=" << resolution;
    out << " dEdxScale=" << dEdxScale;
    return out.str();
}

TPCFitOptions TPCFitOptions::FromMetadata(const std::string& metadata)
{
    TPCFitOptions options;
    options.adaptive = false; // Files predating geometryV1 used a common sigma.
    std::istringstream input(metadata);
    for (std::string token; input >> token;) {
        const auto eq = token.find('=');
        if (eq == std::string::npos) continue;
        const auto key = token.substr(0,eq), value = token.substr(eq+1);
        if (key=="fitResolutionModel") {
            if (value!="geometryV1" && value!="constant")
                throw std::invalid_argument("Unknown fit resolution model "+value);
            options.adaptive = value=="geometryV1";
        } else if (key=="fitResolutionMM" || key=="fitResolutionScale")
            options.resolution = std::stod(value);
        else if (key=="fitReadoutZMM") options.readoutZ = std::stod(value);
        else if (key=="dEdxScale") options.dEdxScale = std::stod(value);
    }
    return options;
}
