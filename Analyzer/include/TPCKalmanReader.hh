#pragma once
#include "TPCHelixTrack.hh"
#include "TFile.h"
#include "TNamed.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <memory>
#include <sstream>
#include <stdexcept>

/// Reads the selected momentum correction and fit status from a tracked ROOT file.
/// Uses metadata to distinguish the active filter from a diagnostic GenFit result.
class TPCKalmanReader {
    using Statuses=TTreeReaderValue<std::vector<int>>;
    using Momenta=TTreeReaderValue<std::vector<double>>;
    std::unique_ptr<Statuses> statuses, pdg, charge;
    std::unique_ptr<Momenta> momenta, py, pz;
public:
    static bool UsesGenfit(TFile* file)
    {
        const auto* config=file ? file->Get<TNamed>("tracking") : nullptr;
        if (!config) return false;
        std::istringstream input(config->GetTitle());
        for (std::string token; input>>token;)
            if (token=="energyLoss=genfit") return true;
        return false;
    }

    explicit TPCKalmanReader(TTreeReader& reader, bool diagnosticGenfit=false)
    {
        auto* tree=reader.GetTree();
        if (diagnosticGenfit || UsesGenfit(tree->GetCurrentFile())) {
            for (const auto* key:{"genfitStatus","genfitPx","genfitPy","genfitPz"})
                if (!tree->GetBranch(key)) throw std::runtime_error(std::string("Missing ")+key);
            statuses=std::make_unique<Statuses>(reader,"genfitStatus");
            if (tree->GetBranch("genfitPdg")) pdg=std::make_unique<Statuses>(reader,"genfitPdg");
            if (tree->GetBranch("genfitCharge")) charge=std::make_unique<Statuses>(reader,"genfitCharge");
            momenta=std::make_unique<Momenta>(reader,"genfitPx");
            py=std::make_unique<Momenta>(reader,"genfitPy");
            pz=std::make_unique<Momenta>(reader,"genfitPz");
        } else if (tree->GetBranch("trackKalmanStatus")) {
            statuses=std::make_unique<Statuses>(reader,"trackKalmanStatus");
            momenta=std::make_unique<Momenta>(reader,"trackKalmanP");
        }
    }

    static bool FieldMatches(TFile& file,double bz)
    {
        const auto* config=file.Get<TNamed>("tracking");
        if (!config) return true;
        const std::string key=UsesGenfit(&file) ? "genfitBz=" : "kalmanBz=";
        std::istringstream input(config->GetTitle());
        for (std::string token; input>>token;)
            if (token.rfind(key,0)==0) return std::abs(std::stod(token.substr(key.size()))-bz)<1.e-10;
        return true;
    }

    bool IsGenfit() const { return bool(py); }
    int Status(size_t index) const { return statuses ? (**statuses).at(index) : 0; }

    int Pdg(size_t index) const { return pdg ? (**pdg).at(index) : 0; }
    int Charge(size_t index) const { return charge ? (**charge).at(index) : 0; }
    // Legacy files and the custom Kalman filter use unit charge.
    int AbsCharge(size_t index) const { return std::max(1,std::abs(Charge(index))); }

    double Momentum(size_t index) const
    {
        if (Status(index)!=1) return TPCKalmanResult::missing;
        const double x=(**momenta).at(index);
        const double p=IsGenfit() ? std::hypot(x,(**py).at(index),(**pz).at(index)) : x;
        if (!(p>0.) || !std::isfinite(p)) throw std::runtime_error("Invalid stored corrected momentum");
        return p;
    }
};
