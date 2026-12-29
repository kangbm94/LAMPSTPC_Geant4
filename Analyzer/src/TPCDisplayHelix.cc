#include "../include/TPCDisplayHelix.hh"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace tpc_view {
Point Helix::At(double s) const
{
    const double phi = phi0 + sense*s/radius;
    return {cx + radius*std::cos(phi), cy + radius*std::sin(phi), z0 + s*std::tan(pitch)};
}

std::vector<double> Helix::Arcs(const std::vector<Point>& ordered) const
{
    std::vector<double> result;
    double previous = phi0, s = 0.;
    for (const auto& p : ordered) {
        const double phi = std::atan2(p.y-cy,p.x-cx);
        s += sense*radius*std::remainder(phi-previous,2.*std::acos(-1.));
        result.push_back(s);
        previous = phi;
    }
    return result;
}

bool Helix::FitForDisplay(const std::vector<Point>& points)
{
    if (points.size() < 3) return false;
    Helix trial = *this;
    const double n = points.size();
    // Geometric circle least squares. At each centre the optimal radius
    // is the mean distance, leaving a two-parameter Gauss-Newton step.
    auto cost = [&](Helix& h) {
        h.radius = 0.;
        for (auto p : points) h.radius += std::hypot(h.cx-p.x,h.cy-p.y)/n;
        double sum = 0.;
        for (auto p : points) {
            const double d = std::hypot(h.cx-p.x,h.cy-p.y)-h.radius;
            sum += d*d;
        }
        return sum;
    };
    double error = cost(trial);
    bool converged = false;
    for (int iter=0; iter<40; ++iter) {
        double xx=0., xy=0., yy=0., gx=0., gy=0., mx=0., my=0.;
        for (auto p : points) {
            const double dx=trial.cx-p.x, dy=trial.cy-p.y, r=std::hypot(dx,dy);
            if (r < 1.e-9) return false;
            const double x=dx/r, y=dy/r;
            xx+=x*x; xy+=x*y; yy+=y*y;
            mx+=x; my+=y;
            gx+=x*(r-trial.radius);
            gy+=y*(r-trial.radius);
        }
        xx-=mx*mx/n; xy-=mx*my/n; yy-=my*my/n;
        const double det=xx*yy-xy*xy;
        if (!(det > 1.e-12*(xx+yy)*(xx+yy))) return false;
        const double dx=(xy*gy-yy*gx)/det, dy=(xy*gx-xx*gy)/det;
        if (std::hypot(dx,dy) < 1.e-7*std::max(1.,trial.radius)) {
            converged=true;
            break;
        }
        double scale=1.;
        while (scale>1.e-6) {
            auto next=trial;
            next.cx+=scale*dx;
            next.cy+=scale*dy;
            const double value=cost(next);
            if (value < error) {
                trial=next;
                error=value;
                break;
            }
            scale*=0.5;
        }
        if (scale<=1.e-6) return false;
    }
    if (!converged || !(trial.radius>0.)) return false;

    // Fit Z on the unwrapped transverse arc, including tracks crossing +/- pi.
    trial.phi0=std::atan2(points.front().y-trial.cy,points.front().x-trial.cx);
    auto arc=trial.Arcs(points);
    if (arc.back()<0.) {
        trial.sense=-trial.sense;
        arc=trial.Arcs(points);
    }
    const double mean=std::accumulate(arc.begin(),arc.end(),0.)/n;
    double zz=0., ss=0., sz=0.;
    for (std::size_t i=0;i<points.size();++i) {
        zz+=points[i].z;
        ss+=(arc[i]-mean)*(arc[i]-mean);
        sz+=(arc[i]-mean)*points[i].z;
    }
    if (ss<1.e-9 || arc.back()<1.e-6) return false;
    trial.pitch=std::atan(sz/ss);
    trial.z0=zz/n-mean*sz/ss;
    if (!std::isfinite(trial.z0) || !std::isfinite(trial.pitch)) return false;
    *this=trial;
    return true;
}
}
