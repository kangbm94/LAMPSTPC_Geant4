#pragma once
#include "TVector3.h"
#include <algorithm>
#include <cmath>

/// Material properties for multiple scattering and mean energy loss in the P20 filter.
/// Lengths are in mm, energies in GeV and stopping power in keV/cm.
struct TPCMaterial {
    const char* name;
    double density;          // g/cm^3
    double radiationLength;  // mm
    double rhoZA;            // electron density / N_A, mmol/cm^3
    double excitation;       // GeV
    double x0, x1, c, a, m;  // density-effect parameters, gas

    // Mean collisional loss for |q|=1 (PDG, Passage of Particles Through
    // Matter, Eq. 34.5, 2022). Input momentum and rest mass in GeV.
    double MeanLoss(double momentum, double mass) const
    {
        constexpr double electron = .00051099895;
        constexpr double K = .307075;
        const double bg = momentum/mass;
        const double gamma = std::hypot(1.,bg);
        const double beta2 = bg*bg/(1.+bg*bg);
        const double ratio = electron/mass;
        const double transfer = 2.*electron*bg*bg;
        const double wMax = transfer/(1.+2.*gamma*ratio+ratio*ratio);
        const double x = std::log10(bg);
        const double delta = x<x0 ? 0. : 2.*std::log(bg)-c+a*std::pow(std::max(0.,x1-x),m);
        return K*rhoZA/beta2*(.5*std::log(transfer*wMax/(excitation*excitation))-beta2-.5*delta);
    }
};

/// Supplies material properties along the filter trajectory. The current model uses P20 throughout.
class TPCGeometryManager {
public:
    // Snapshot from G4Material and G4IonisParamMat in Geant4 11.5, using
    // LAMPSTPC.cc GetP20() (80% G4_Ar, 20% G4_METHANE by volume).
    inline static constexpr TPCMaterial P20{
        "P20", .0014630382, 141070.8079501442, .6822799820484938, 158.1596313217105e-9,
        2., 4., 11.69542285085723, .3106353098601301, 3.
    };

    // Position in detector coordinates (mm). Currently the entire path is gas.
    const TPCMaterial& MaterialAt(const TVector3& /*position*/) const { return P20; }
};
