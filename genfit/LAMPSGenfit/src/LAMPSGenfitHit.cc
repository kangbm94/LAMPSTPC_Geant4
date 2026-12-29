#include "LAMPSGenfitHit.hh"
#include <SpacepointMeasurement.h>
#include <TDecompChol.h>
#include <cmath>
#include <stdexcept>

LAMPSGenfitHit::LAMPSGenfitHit(int index, int layer, const TVector3& position,
                               double edep, const TMatrixDSym& covariance)
    : index_(index), layer_(layer), position_(position), edep_(edep), covariance_(covariance)
{
    if (index<0 || layer<0 || !std::isfinite(position.Mag2()) || !std::isfinite(edep) || edep<0.)
        throw std::invalid_argument("Invalid TPC cluster");
    if (covariance.GetNrows()!=3 || covariance.GetRowLwb()!=0)
        throw std::invalid_argument("Expected a 3x3 position covariance in mm^2");
    for (int i=0; i<3; ++i)
        for (int j=0; j<=i; ++j)
            if (!std::isfinite(covariance(i,j)) || covariance(i,j)!=covariance(j,i))
                throw std::invalid_argument("Expected a finite symmetric covariance");
    if (!TDecompChol(covariance).Decompose())
        throw std::invalid_argument("Expected a positive definite covariance");
}

std::unique_ptr<genfit::SpacepointMeasurement> LAMPSGenfitHit::Measurement() const
{
    // GenFit uses cm and cm^2. Preserve off-diagonal terms.
    TVectorD xyz(3);
    for (int i=0; i<3; ++i) xyz(i)=position_[i]/10.;
    TMatrixDSym cov(covariance_);
    cov *= .01;
    return std::make_unique<genfit::SpacepointMeasurement>(xyz,cov,layer_,index_,nullptr);
}
