/// @file
/// @brief Pass validated command settings and output paths to the TPC studies and performance analysis.

#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "TPCPerformance.hh"
#include "src/TPCPositionResolution.C"

namespace analyzer {
/// Measure efficiency, momentum resolution and fit quality using truth stored in the tracked file.
void TPCPerformance(const Run& r)
{
    const auto stem=std::filesystem::path(r.output).replace_extension().string();
    const auto error=tpc_performance::Run(r.input,r.params.policy,r.params.bz,stem,r.params.performanceMode=="ion",
                                         r.params.fit.dEdxScale,r.params.tofSigmaPs,r.params.genfit.ions);
    if (!error.empty()) throw std::runtime_error(error);
}

void TPCPositionResolution(const Run& r)
{
    const auto& p=r.params;
    ::TPCPositionResolution(r.input.c_str(),r.second.c_str(),p.stride,p.fit.readoutZ,
                            p.maxEvents,p.diffusionT,p.diffusionL);
}
}
