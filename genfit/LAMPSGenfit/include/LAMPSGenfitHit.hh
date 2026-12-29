#pragma once

#include <TMatrixDSym.h>
#include <TVector3.h>
#include <memory>

namespace genfit { class SpacepointMeasurement; }

// One reconstructed TPC cluster. The index is local to the Analyzer event.
class LAMPSGenfitHit {
public:
    LAMPSGenfitHit(int clusterIndex, int layer, const TVector3& positionMM,
                   double edepEV, const TMatrixDSym& covarianceMM2);
    int ClusterIndex() const { return index_; }
    int Layer() const { return layer_; }
    const TVector3& Position() const { return position_; }
    double Edep() const { return edep_; }
    const TMatrixDSym& Covariance() const { return covariance_; }
    std::unique_ptr<genfit::SpacepointMeasurement> Measurement() const;

private:
    int index_, layer_;
    TVector3 position_;
    double edep_;
    TMatrixDSym covariance_;
};
