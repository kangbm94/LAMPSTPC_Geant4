/// @file
/// @brief Run Xi reconstruction and efficiency studies with the configured field and selection cuts.

#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "src/CompareXiHough.C"

namespace analyzer {
void ReconstructXi(const Run& r)
{
    const auto error=xi_reco::Run(r.input,r.output,r.params.bz,r.params.xi);
    if (!error.empty()) throw std::runtime_error(error);
}

void XiEfficiency(const Run& r)
{
    xi_eff::Run(r.input,r.params.bz,r.params.xi);
}

void CompareXiHough(const Run& r)
{
    const auto error=xi_compare::Run(r.input.c_str(),r.second.c_str(),r.params.bz,r.params.xi);
    if (!error.empty()) throw std::runtime_error(error);
}
}
