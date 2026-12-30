#pragma once
#include "TPCOwnership.hh"
#include "TPCP20.hh"
#include "TPCTOF.hh"
#include "TH1D.h"

namespace tpc_performance {
/// Pairs a simulated particle with its selected reconstructed track, if any,
/// and stores the momentum residual, cluster quality and fit statistics.
struct Particle {
    int eventID, trackID, pdg;
    double charge, pGen, cosTheta;
    int recoIndex = -1, nCandidates = 0, nClusters = 0;
    double length = missing, pFit = missing, deltaPOverP = missing;
    double dEdx = missing; // trackdEdx in eV/mm for the selected match
    int parentID = -1, primaryID = -1, fitted = 0;
    ClusterQuality quality{};
    int patternflag = -1;
    double trackPurity = missing; // Original cluster-vote purity from tracking
    int kalmanStatus = 0, genfitStatus = 0;
    int genfitPdg = 0, genfitCharge = 0;
    int fitAbsCharge = 1; // Charge used for pFit, independent of diagnostic GenFit results.
    double rigidity = missing;
    double pHelix = missing, pGenfit = missing, genfitPValue = missing;
    int ndf = 0;
    double chi2 = missing, chi2Ndf = missing, pValue = missing;
    TOFResult tof{};
    int pidDEdxPdg=0, pidCombinedPdg=0; // signed pre-fit hypotheses, 0 if unavailable
    void Bind(TTree& tree);
};

constexpr double pValueCut = .01;
/// Accumulates multiplicity, species, momentum and angles for all generated primaries.
struct GeneratorSummary {
    Ints multiplicity;
    std::map<int,long long> species;
    Reals momentum;
    std::string mode, seed;
    TH1D theta{"generatorTheta","Polar angle;#theta (degrees);Primaries",36,0.,180.};
    TH1D phi{"generatorPhi","Azimuth;#phi (degrees);Primaries",36,-180.,180.};
    TH1D cosine{"generatorCosTheta","Polar cosine;cos #theta;Primaries",40,-1.,1.};
    void Add(int pdg, double px, double py, double pz);
    void Plot(const std::string& stem);
};

/// Collects cluster pulls, fit statistics, probabilities and track purity for the performance plots.
struct FitQuality {
    TH1D xy{"clusterPullXY","Cluster pulls;Signed pull;Clusters",120,-6.,6.};
    TH1D z{"clusterPullZ","Cluster pulls;Signed pull;Clusters",120,-6.,6.};
    TH1D chi2{"trackChi2","Fit statistic;#chi^{2};Tracks",120,0.,300.};
    TH1D reduced{"trackChi2Ndf","Reduced fit statistic;#chi^{2} / ndf;Tracks",120,0.,6.};
    TH1D probability{"trackPValue","Helix fit probability;p-value;Tracks",100,0.,1.};
    TH1D genfitProbability{"genfitPValue","GenFit probability;p-value;Tracks",100,0.,1.};
    TH1D purity{"trackPurity","Track purity;Fraction of clusters from the winning track;Tracks",50,0.,1.};
    static void FillFraction(TH1D& h, double value)
    {
        if (value>=0. && value<=1.) h.Fill(value==1. ? 1.-1.e-12 : value);
    }
    void Plot(const std::string& stem);
};

using Primary = Particle; // Existing ROOT macros use this name for generated primaries.
/// Signed generated identities used for the ion PID matrix and performance plots.
struct Species {
    int pdg;
    const char *key, *label;
};
inline constexpr Species speciesList[]={
    {-211,"PiMinus","#pi^{-}"}, {211,"PiPlus","#pi^{+}"}, {2212,"Proton","p"},
    {1000010020,"Deuteron","d"}, {1000010030,"Triton","t"},
    {1000020030,"He3","^{3}He"}, {1000020040,"He4","^{4}He"},
    {1000030060,"Li6","^{6}Li"}, {1000030070,"Li7","^{7}Li"}
};
std::vector<Particle> Match(std::map<int,Particle>& particles, const Winners& winners, const Ints& fitted,
           const Ints& nClusters, const Reals& length, const Reals& radius,
           const Reals& pitch, double bz);

/// Pre-fit score distributions for matched primaries, grouped by generated species.
std::vector<std::string> PIDScoreFigures();
void PlotPIDScores(const std::vector<Primary>& rows, const std::string& stem, bool ionMode,
                   bool pidIons, double dEdxScale, double tofSigmaPs);

double Quantile(const Reals& sorted, double fraction);
double Width68(const Reals& sorted);
void Plot(const std::vector<Primary>& rows, const std::string& stem, const std::string& policy,
          double bz, long long different, long long tracks, bool hasGenfit=false, bool ionMode=false,
          double dEdxScale=tpc_p20::defaultDEdxScale, double tofSigmaPs=TOFMatcher::defaultSigmaPs);
std::string Run(const std::string& tracked, const std::string& policy, double bz,
                const std::string& output, bool ionMode=false,
                double dEdxScale=tpc_p20::defaultDEdxScale, double tofSigmaPs=TOFMatcher::defaultSigmaPs,
                bool pidIons=true);
}
