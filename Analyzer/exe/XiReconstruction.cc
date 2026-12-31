/// @file
/// @brief Run Xi reconstruction and efficiency studies with the configured field and selection cuts.

#include "AnalyzerApp.hh"
#include "AnalyzerParameterManager.hh"
#include "src/XiReconstructionEfficiency.C"

namespace analyzer {
void XiReconstruction(const Run& r)
{
    const auto error=xi_reco::Run(r.input,r.output,r.params.bz,r.params.xi);
    if (!error.empty()) throw std::runtime_error(error);
}

void XiReconstructionEfficiency(const Run& r)
{
    xi_eff::Run(r.input,r.params.bz,r.params.xi);
}
}
