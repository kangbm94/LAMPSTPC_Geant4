#include "../exe/src/TPCPositionResolution.C"

int PositionResolutionTest()
{
    using namespace tpc_position;
    Distribution sample;
    for (int i=-50;i<=50;++i) sample.Add(i,4.*i);
    auto widths=sample.Measure();
    if (std::abs(widths.estimate-68.)>1.e-8) return 1;
    if (std::abs(ElectronSigma(250.,.12)-.6)>1.e-12 || ElectronSigma(0.,.3)!=0.) return 5;
    // At (200,0), a tangent (1,1,sqrt(2)) has 45 degrees of both
    // incidence and dip. Rotating the detector frame preserves the spans.
    for (double rotation:{0.,1.75}) {
        const double u=std::cos(rotation),v=std::sin(rotation);
        TPCHitCluster hit;
        hit.x=200.*u; hit.y=200.*v;
        TPCHelixTrack track;
        track.helix_cx=100.*u-100.*v; track.helix_cy=100.*v+100.*u;
        track.helix_r=std::hypot(100.,100.);
        track.helix_dz=-std::acos(-1.)/4.;
        const auto g=LocalGeometry(track,hit);
        if (std::abs(g.incidence-45.)>1.e-8 || std::abs(g.dip-45.)>1.e-8 ||
            std::abs(g.spanPhi-lamps_pad::step)>1.e-8 || std::abs(g.spanZ-lamps_pad::step*std::sqrt(2.))>1.e-8)
            return 6;
        track.helix_cx=100.*u; track.helix_cy=100.*v; track.helix_r=100.;
        const auto tangent=LocalGeometry(track,hit);
        if (std::abs(tangent.incidence-90.)>1.e-8 || std::isfinite(tangent.spanZ)) return 7;
    }
    // Normal incidence at (200,0), zero dip. Check the readout convention,
    // the two drift trends, the inclination terms and saturation at tangency.
    TPCHelixTrack radial;
    radial.helix_cx=200.; radial.helix_cy=100.; radial.helix_r=100.;
    TPCHitCluster hit;
    hit.x=200.; hit.z=-600.;
    const auto near=radial.Resolution(hit);
    const auto far=radial.Resolution(hit,0.);
    if (std::abs(near.sigmaXY-std::sqrt(.514298097))>1.e-7 ||
        std::abs(near.sigmaZ-std::sqrt(.019753608))>1.e-7 ||
        far.sigmaXY>=near.sigmaXY || far.sigmaZ<=near.sigmaZ) return 8;
    radial.helix_dz=.6;
    if (radial.Resolution(hit).sigmaZ<=near.sigmaZ) return 9;
    radial.helix_cx=100.; radial.helix_cy=0.;
    const auto edge=radial.Resolution(hit);
    if (!(edge.sigmaXY>near.sigmaXY && std::isfinite(edge.sigmaXY+edge.sigmaZ))) return 10;
    const auto old=TPCFitOptions::FromMetadata("fitResolutionMM=1.5");
    if (old.adaptive || old.resolution!=1.5) return 11;

    for (int sign:{-1,1}) {
        TPCHelixTrack t;
        t.helix_cx=80.; t.helix_cy=-150.; t.helix_r=200.;
        t.sense=sign; t.phi0=sign*3.08; t.helix_z0=-215.; t.helix_dz=.36*sign;
        Clusters c(27);
        for (int i=0;i<int(c.size());++i) {
            const auto p=t.PositionAt(i*30.);
            c[i].x=p.X(); c[i].y=p.Y(); c[i].z=p.Z();
            t.clusterIndices.push_back(i);
        }
        for (int i:{0,13,26}) {
            auto measured=c;
            auto& p=measured[i];
            p.x+=.75*(p.x-t.helix_cx)/t.helix_r;
            p.y+=.75*(p.y-t.helix_cy)/t.helix_r;
            p.z-=1.5;
            TPCHelixTrack fit=t;
            if (!fit.FitChi2(measured,1.)) return 2;
            if (!fit.fitConverged || fit.fitIterations>6) return 12;
            double chi2=0.;
            for (int j=0;j<int(measured.size());++j) {
                const auto residual=Distance(fit,measured,j,j);
                const auto width=fit.Resolution(measured[j]);
                chi2+=std::pow(residual.xy/width.sigmaXY,2)+std::pow(residual.z/width.sigmaZ,2);
            }
            if (std::abs(chi2-fit.chi2)>1.e-7) return 13;
            auto displaced=t;
            displaced.helix_dz+=.06;
            if (!displaced.FitChi2(measured) || displaced.fitIterations<2 ||
                !displaced.fitConverged) return 14;
            auto legacy=t;
            if (!legacy.FitChi2(measured,old) || legacy.fitIterations!=1) return 15;
            for (bool adaptive : {true,false}) {
                const auto& h=adaptive ? fit : legacy;
                std::vector<double> xy(measured.size()),z(measured.size());
                h.FillPulls(measured,adaptive ? TPCFitOptions{} : old,xy,z);
                double sum=0.;
                for (int j=0; j<int(measured.size()); ++j) {
                    sum+=xy[j]*xy[j]+z[j]*z[j];
                    if (adaptive) {
                        const auto d=Distance(h,measured,j,j);
                        const auto sigma=h.Resolution(measured[j]);
                        if (std::abs(xy[j]-d.xy/sigma.sigmaXY)>1.e-8 ||
                            std::abs(z[j]-d.z/sigma.sigmaZ)>1.e-8) return 16;
                    }
                }
                if (std::abs(sum-h.chi2)>1.e-7) return 17;
            }
            Measurement m;
            if (!Measure(fit,measured,i,m)) return 3;
            if (std::abs(m.out.xy-.75)>1.e-4 || std::abs(m.out.z+1.5)>1.e-4) return 4;
        }
    }
    return 0;
}
