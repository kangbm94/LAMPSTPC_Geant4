/// @file
/// @brief Pass validated command settings and output paths to the TPC studies and performance analysis.

#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "TPCPerformance.hh"
#include "src/RefitTPC.C"
#include "src/CompareTPCRefit.C"
#include "src/CheckTPCDiffusion.C"
#include "src/PropagateTPC.C"
#include "src/TPCPositionResolution.C"

namespace analyzer {
void RefitTPC(const Run& r)
{
    const auto& p=r.params;
    const auto error=tpc_refit::Run(r.input,r.output,{p.propagation,{},p.removal,p.recover},
                                    p.genfit,p.fit.dEdxScale);
    if (!error.empty()) throw std::runtime_error(error);
}

/// Measure efficiency, momentum resolution and fit quality using truth stored in the tracked file.
void TPCPerformance(const Run& r)
{
    const auto stem=std::filesystem::path(r.output).replace_extension().string();
    const auto error=tpc_performance::Run(r.input,r.params.policy,r.params.bz,stem,r.params.performanceMode=="ion",
                                         r.params.fit.dEdxScale,r.params.tofSigmaPs,r.params.genfit.ions);
    if (!error.empty()) throw std::runtime_error(error);
}

void CompareTPCRefit(const Run& r)
{
    const auto error=refit_comparison::Run(r.input.c_str(),r.second.c_str(),r.params.bz);
    if (!error.empty()) throw std::runtime_error(error);
}

void CheckTPCDiffusion(const Run& r)
{
    const auto error=tpc_diffusion::Run(r.input.c_str());
    if (!error.empty()) throw std::runtime_error(error);
}

void PropagateTPC(const Run& r)
{
    const auto& p=r.params;
    const auto error=tpc_propagation::Inspect(r.input.c_str(),p.entry,p.track,
                                              p.includeAssigned,p.propagation,r.output.c_str());
    if (!error.empty()) throw std::runtime_error(error);
}

void TPCPositionResolution(const Run& r)
{
    const auto& p=r.params;
    ::TPCPositionResolution(r.input.c_str(),r.second.c_str(),p.stride,p.fit.readoutZ,
                            p.maxEvents,p.diffusionT,p.diffusionL);
}
}
