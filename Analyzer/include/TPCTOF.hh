#pragma once
#include "TPCHelixTrack.hh"
#include "TTreeReaderValue.h"
#include <memory>

namespace tpc_performance {
/// A reconstructed flight, shared by the track and selected-primary trees.
/// Distances in mm, times in ns, momenta in GeV/c and masses in GeV/c^2.
struct TOFResult {
    int status=0, index=-1, detector=-1, segment=-1;
    double distance=missing, path=missing, time=missing, beta=missing;
    double pOverQ=missing, mass2=missing, mass2OverQ2=missing;

    void Bind(TTree& tree);
    void Measure(double momentum, int absCharge, int sign);
};

/// Match energy-weighted scintillator positions to extrapolated TPC helices.
/// No simulated particle identity, hit ownership or simulated path is needed.
class TOFMatcher {
public:
    struct Hit {
        int detector, segment;
        TVector3 position;
        double time;
    };
    // Shared by tracking and performance. Register before reading the first entry.
    class HitReader {
        using D=TTreeReaderValue<Reals>;
        using I=TTreeReaderValue<Ints>;
        std::unique_ptr<D> x,y,z,time;
        std::unique_ptr<I> detector,segment;
    public:
        HitReader(TTreeReader& reader,TTree& tree);
        std::vector<Hit> Read() const;
    };
    static constexpr double matchWindow=45.; // mm
    static constexpr double defaultSigmaPs=300.;
    static std::vector<TOFResult> Match(const std::vector<TPCHelixTrack>& tracks,
                                        const std::vector<Hit>& hits, int eventID, double sigmaPs);

    TOFMatcher(TTreeReader& reader, TTree& tree);
    void Read(int eventID, double sigmaPs, double bz, const Ints& fitted,
              const Reals& radius, const Reals& pitch, const Reals& length);
    TOFResult Result(size_t i, double momentum, int absCharge) const;

private:
    using D=TTreeReaderValue<Reals>;
    using I=TTreeReaderValue<Ints>;
    std::unique_ptr<D> cx,cy,z0,phi;
    std::unique_ptr<I> sense;
    HitReader hitReader;
    Ints signs;
    std::vector<TOFResult> matches;
};
}
