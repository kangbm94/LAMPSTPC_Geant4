#include "../include/LoadAnalyzer.hh"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

namespace TrackingChecks {
constexpr int lastSector=lamps_pad::nSectors;
constexpr int firstEdge=lamps_pad::half[0];
constexpr int firstPartial=lamps_pad::nFullLayers;

void Check(bool condition, const char* reason)
{
    if (!condition) throw std::runtime_error(reason);
}

TPCHit Pad(int sector, int layer, int row, double z, double energy = 1.)
{
    using namespace lamps_pad;
    for (const auto& cell : table().cells) {
        if (cell.layer != layer || cell.j != std::abs(row)) continue;
        const auto v = axis[sector-1];
        double x = 0., y = 0.;
        for (auto p : cell.vertices) {
            const auto u = row > 0 ? p.x : -p.x;
            x += (v.x*p.y+v.y*u)/cell.vertices.size();
            y += (v.y*p.y-v.x*u)/cell.vertices.size();
        }
        const auto a = FindLAMPSPad(x,y,z);
        Check(a.sector == sector && a.layer == layer && a.row == row, "Pad lookup mismatch");
        return {sector,layer,row,x,y,z,energy};
    }
    throw std::runtime_error("No such pad");
}

void CheckPadBins()
{
    std::vector<bool> seen(lamps_pad::nPads+1);
    int count=0;
    for (int s=1; s<=lastSector; ++s) {
        for (const auto& cell : lamps_pad::table().cells) for (int sign : {-1,1}) {
            const auto pad=cell.address(s,sign);
            const int bin=pad.planeBin();
            Check(bin>=1 && bin<=lamps_pad::nPads && !seen[bin], "Invalid or duplicate pad bin");
            seen[bin]=true;
            ++count;
        }
    }
    Check(count==lamps_pad::nPads, "Incomplete pad plane");
}

void CheckClustering()
{
    TPCHitClustering clustering;
    Check(!lamps_pad::validAddress(1,-1,1) &&
          !lamps_pad::validAddress(1,lamps_pad::nLayers,1) &&
          !lamps_pad::validAddress(lastSector+1,0,1), "Invalid pad address");
    for (int l=0; l<lamps_pad::nLayers; ++l) {
        const int edge = lamps_pad::half[l];
        Check(!lamps_pad::validAddress(1,l,edge+1) && !lamps_pad::validAddress(1,l,0),
              "Invalid signed row");
        auto center=clustering.Run({Pad(1,l,-1,0),Pad(1,l,1,0)});
        Check(center.size()==(lamps_pad::isFullLayer(l) ? 1u : 2u), "Central rows and gaps");
        for (int s = 1; s <= lastSector; ++s) {
            const int next = s%lastSector+1;
            auto a = Pad(s,l,edge,-5.);
            auto b = Pad(next,l,-edge,10.,3.);
            Check(std::hypot(a.x-b.x,a.y-b.y) < 12., "Wrong facing edges");
            auto c = clustering.Run({b,a});
            Check(c.size()==1 && c[0].sectorMask==((1<<(s-1)) | (1<<(next-1))), "Sector wrap");
            Check(c[0].edep==4. && c[0].z==6.25 && c[0].x==(a.x+3.*b.x)/4. &&
                  c[0].y==(a.y+3.*b.y)/4., "Energy weighting");
            Check(c[0].sigmaX>0. && c[0].sigmaY>0. && c[0].sigmaZ>0., "Missing uncertainty");
            b.z += 0.01;
            Check(clustering.Run({a,b}).size()==2, "Pair Z cut");
            b.z = 0.;
            clustering.crossSectors = false;
            Check(clustering.Run({a,b}).size()==2, "Sectors should be separate");
            clustering.crossSectors = true;
        }
    }
    std::vector<TPCHitClustering::Link> links;
    const auto chain=clustering.Run({Pad(2,1,1,0,8),Pad(2,1,2,12),Pad(2,1,3,22)},&links);
    Check(chain.size()==1 && links.size()==2 && chain[0].hitIndices.size()==3 &&
          chain[0].edep==10. && std::abs(chain[0].z-3.4)<1e-9,"Chain beyond seed and mean");
    Check(clustering.Run({Pad(2,1,1,0),Pad(2,1,1,15),Pad(2,1,1,30)}).size()==1,
          "Inclusive links on the same pad");
    Check(clustering.Run({Pad(2,1,1,0),Pad(2,1,1,15.01)}).size()==2,"Separated pad samples");
    Check(clustering.Run({Pad(2,1,1,0),Pad(2,1,3,0)}).size()==2,"Empty column");
    Check(clustering.Run({Pad(2,1,3,2),Pad(2,1,2,15),Pad(2,1,1,0)}).size()==1,
          "Higher Z hit bridges two existing components");
    Check(clustering.Run({Pad(2,1,1,0),Pad(2,1,2,12),Pad(2,1,3,27.01)}).size()==2,
          "Excessive gap breaks the chain");
    Check(clustering.Run({Pad(lastSector,0,firstEdge-1,0),Pad(1,0,-firstEdge,24),Pad(lastSector,0,firstEdge,12)}).size()==1,
          "Chain across sector seam");
    Check(clustering.Run({Pad(2,1,1,0),Pad(2,2,1,0)}).size()==2,"Different layers");
    Check(clustering.Run({}).empty(),"Empty event");
}

void CheckChargeSharing()
{
    // Both pads straddle zero. Only the energy-weighted cluster Z determines acceptance.
    for (double energy : {1.,2.,3.}) {
        const auto groups=TPCHitClustering{}.Run({Pad(1,0,-1,-2.),Pad(1,0,1,1.,energy)});
        Check(groups.size()==1 && pad_view::detail::ChargeSample::PassesZ(groups.front())==(energy>2.),
              "Charge plot requires strictly positive cluster Z");
    }
    // Two Z samples on one pad. Rotate the example around the chamber so
    // using detector X instead of sector-local X fails this check.
    for (int sector=1;sector<=lastSector;++sector) {
        std::vector<TPCHit> hits{Pad(sector,0,-1,0.),Pad(sector,0,-1,6.),Pad(sector,0,1,3.,2.)};
        hits[0].electrons=2;
        hits[1].electrons=4;
        hits[2].electrons=2;
        const auto groups=TPCHitClustering{}.Run(hits);
        Check(groups.size()==1,"Charge-sharing fixture split");
        const auto shares=TPCClusterStudy::ChargeShares(groups[0],hits);
        Check(shares.usesElectrons && shares.pads.size()==2 &&
              shares.pads[0].fraction==.75 && shares.pads[1].fraction==.25,
              "Sum electron counts once per physical pad");
        const auto half=.5*std::hypot(hits[0].x-hits[2].x,hits[0].y-hits[2].y);
        Check(std::abs(shares.pads[0].dx-half)<1.e-10 && std::abs(shares.pads[1].dx+half)<1.e-10,
              "Offset must be centroid minus pad along increasing local row");
        hits[1].electrons=-1;
        const auto fallback=TPCClusterStudy::ChargeShares(groups[0],hits);
        Check(!fallback.usesElectrons && fallback.pads[0].fraction==.5 && fallback.pads[1].fraction==.5,
              "Use energy for the entire cluster if a count is missing");
        hits.pop_back();
        const auto single=TPCHitClustering{}.Run(hits);
        Check(single.size()==1 && !TPCClusterStudy::ChargeShares(single[0],hits).IsShared(),
              "Multiple Z samples on one physical pad do not share charge");
    }
}

void CheckClusterStudy()
{
    TPCClusterStudy study;
    study.hits={Pad(lastSector,0,firstEdge,2.),Pad(1,0,-firstEdge,5.,2.),Pad(1,0,-firstEdge,9.),
                Pad(1,0,1-firstEdge,55.),Pad(1,1,-11,4.)};
    study.policy.maxZSpan=3.;
    study.Recluster();
    Check(study.seed==0 && study.Offset(1)==1 && study.DeltaZ(1)==3.,"Wrapped column or seed Z");
    Check(study.Member(1) && !study.Member(2) && !study.Member(3),"Membership at inclusive cut");
    Check(study.nearby.size()==4 && study.nearby.back()==3,"Show out-of-window hits on one layer");
    Check(study.clusters[study.selected].z==4.,"Weighted centroid in inspector");
    const auto diag=study.diagnostics.at(study.selected);
    Check(diag.span==3. && diag.gap==4. && diag.neighbor==study.owner[2],
          "Monitor full span and closest other sample on one pad");
    Check(diag.memberHit==1 && diag.otherHit==2,"Identify the pair defining the gap");
    Check(study.diagnostics[study.owner[4]].neighbor==-1,"Ignore other layers");
    study.anchor=1;
    const auto loose=study.CountsAt(3.), tight=study.CountsAt(2.);
    Check(loose.members==2 && tight.members==1 && loose.clusters+1==tight.clusters,
          "Trial cut follows anchor");
    Check(study.policy.maxZSpan==3. && study.Member(0),"Trial changed live selection");
    study.policy.maxZSpan=2.;
    study.Recluster();
    Check(!study.Member(0) && study.seed==1,"Follow selected pad through split");
    study.policy.maxZSpan=3.;
    study.Recluster();
    Check(study.seed==0 && study.anchor==1,"Preserve anchor through merge");
    study.policy.crossSectors=false;
    study.Recluster();
    Check(!study.Member(0) && study.Offset(0)==-1,"Show excluded sector neighbor");
    Check(study.diagnostics[study.owner[0]].gap==3.,"Monitor across disabled sector seam");
    study.hits={Pad(1,firstPartial,-1,0.),Pad(1,firstPartial,1,0.)};
    study.anchor=-1;
    study.Recluster();
    Check(study.diagnostics[0].neighbor==-1,"Ignore inactive gap in monitor");
    study.hits.clear();
    study.Recluster();
    Check(study.diagnostics.empty() && study.selected==-1,"Empty event monitor");
    Check(TPCHitClustering::ColumnOffset(Pad(1,firstPartial,-1,0.),Pad(1,firstPartial,1,0.))==
          2*lamps_pad::skip(firstPartial)+1,"Clipped columns");
}

void CheckRepeatedLayers()
{
    TPCClusterStudy s;
    s.hits={Pad(lastSector,0,firstEdge,0.),Pad(1,0,-firstEdge,1.),Pad(1,0,1-firstEdge,20.),Pad(1,1,-11,21.),
            Pad(1,0,1-firstEdge,40.),Pad(1,0,1-firstEdge,60.)};
    s.padTracks={{0,0,2},{0},{0,3},{0},{0},{7}};
    s.Recluster();
    Check(s.repeats.size()==1 && s.repeats[0].track==0 && s.repeats[0].ids.size()==3,
          "Distinct clusters per track and layer including mixed pads");
    Check(!s.repeated[s.owner[3]] && !s.repeated[s.owner[5]],"Independent layers and tracks");
    s.policy.crossSectors=false;
    s.Recluster();
    Check(s.repeats[0].ids.size()==4,"Recompute track multiplicity at a sector boundary");
    s.padTracks={{9},{6},{7},{9},{8},{}};
    s.Recluster();
    Check(s.repeats.empty(),"Do not group different tracks on one layer");
}

void CheckPatterns()
{
    std::vector<TPCHitCluster> clusters;
    for (int sign : {-1,1}) {
        const double alpha = sign>0 ? 3.10 : 0.05;
        for (int layer=2; layer<36; ++layer) {
            if (layer==17) continue;
            const double rho = lamps_pad::layerRadius(layer);
            const double halfAngle = std::asin(rho/1400.);
            TPCHitCluster h;
            h.layer = layer;
            h.x = rho*std::cos(alpha+sign*halfAngle);
            h.y = rho*std::sin(alpha+sign*halfAngle);
            h.z = -250.+sign*0.4*1400.*halfAngle;
            h.edep = 10.;
            clusters.push_back(h);
        }
    }
    for (const std::string mode : {"following","hough","hybrid"}) {
        auto recognition = TPCPatternRecognition::Make(mode);
        const std::string expected = mode=="hybrid" ? "following+hough" : mode;
        Check(recognition.Methods()==expected,"Wrong pattern finders enabled");
        auto tracks = recognition.Run(clusters);
        Check(tracks.size()==2,"Expected two seeds");
        std::set<int> seen;
        for (auto& t : tracks) {
            Check(mode=="hybrid" || t.method==mode,"Track from an unselected finder");
            Check((t.method=="following" && t.patternflag==0) ||
                  (t.method=="hough" && t.patternflag==1),"Incorrect finder flag");
            Check(t.clusterIndices.size()==33,"Lost cluster across a skipped layer");
            const auto& first = clusters.at(t.clusterIndices[0]);
            const int sign = first.x<0. ? 1 : -1;
            Check(t.sense==sign && std::abs(t.helix_r-700.)<1. &&
                  std::abs(t.helix_z0-first.z)<0.2 &&
                  std::abs(t.helix_dz-sign*std::atan(0.4))<0.002,"Incorrect helix seed");
            Check(t.edep==330 && t.length>0 && t.dEdx>0. &&
                  t.dEdx==t.TruncatedDEdx(clusters), "Seed energy or dEdx");
            for (int i : t.clusterIndices) Check(seen.insert(i).second,"Reused cluster");
            Check(t.FitChi2(clusters) && t.fitted && t.chi2<1.e-10 && t.ndf==61 &&
                  std::abs(t.helix_r-700.)<1.e-5 && t.sense==sign,"Exact helix fit");
        }
        Check(recognition.Run({}).empty(),"Empty recognition");
    }
    TPCHelixTrack singular;
    singular.clusterIndices={0,1,2};
    Check(!singular.Initialize(std::vector<TPCHitCluster>(3)), "Degenerate seed");
}

void CheckTruncatedLoss()
{
    // For a circle through the origin, rho = 2 R sin(alpha).
    TPCHelixTrack t;
    t.helix_cx=t.helix_r=250.;
    t.helix_dz=std::acos(.8);
    std::vector<TPCHitCluster> clusters;
    auto append=[&](double cosAlpha,double energy) {
        const double sinAlpha=std::sqrt(1.-cosAlpha*cosAlpha);
        const double rho=2.*t.helix_r*sinAlpha;
        TPCHitCluster c;
        c.x=rho*sinAlpha;
        c.y=rho*cosAlpha;
        c.edep=energy;
        t.clusterIndices.push_back(clusters.size());
        clusters.push_back(c);
    };
    append(.5,50.);
    for (double e:{10.,20.,30.,40.}) append(.8,e);
    // The largest deposit has a longer path. Drop 40 eV, keep 50 eV.
    const double expected=110.*.8/(lamps_pad::padLength*(2.+3./.8));
    Check(std::abs(t.TruncatedDEdx(clusters)-expected)<1.e-12,"Path-weighted lowest four of five");
    append(.8,10000.);
    clusters[0].sectorMask=3;
    t.helix_dz=-t.helix_dz;
    std::reverse(t.clusterIndices.begin(),t.clusterIndices.end());
    Check(std::abs(t.TruncatedDEdx(clusters)-expected)<1.e-12,"Round down, count boundary cluster once");
    append(0.,1.);
    Check(std::abs(t.TruncatedDEdx(clusters)-expected)<1.e-12,"Skip tangency before truncation");
    t.clusterIndices={6};
    Check(t.TruncatedDEdx(clusters)==0.,"No valid path");
}

void CheckFit()
{
    // Cross the azimuth wrap in both directions, with nonzero pitch and noise.
    for (int sign : {-1,1}) {
        std::vector<TPCHitCluster> clusters;
        TPCHelixTrack seed;
        for (int i=0; i<32; ++i) {
            const double a = sign*(3.+i*0.025);
            TPCHitCluster c;
            c.x = 220.+400.*std::cos(a)+0.6*std::sin(1.3*i);
            c.y = -30.+400.*std::sin(a)+0.7*std::cos(1.7*i);
            c.z = 10.+sign*12.*i+std::sin(2.1*i);
            c.edep = i+1;
            clusters.push_back(c);
            seed.clusterIndices.push_back(i);
        }
        Check(seed.Initialize(clusters),"Noisy seed");
        std::vector<TPCHelixTrack> tracks{seed};
        TPCTrackFit fit;
        fit.Run(clusters,tracks);
        const auto& t = tracks.front();
        Check(t.fitted && t.ndf==59 && t.chi2>0. && t.chi2<t.seedChi2,"Fit improvement");
        Check(t.sense==sign && std::abs(t.helix_r-400.)<5. &&
              std::abs(t.helix_cx-220.)<5. && std::abs(t.helix_cy+30.)<5. &&
              std::abs(t.helix_z0-10.)<2. && std::abs(t.helix_dz-sign*std::atan(1.2))<0.01,
              "Fitted helix parameters");
        Check(t.edep==seed.edep && t.dEdx>0. && t.dEdx==t.TruncatedDEdx(clusters) &&
              std::abs(t.length-310.*std::hypot(1.,1.2))<2., "Fitted length and energy");
        auto scaled = seed;
        Check(scaled.FitChi2(clusters,2.) && std::abs(t.chi2-4.*scaled.chi2)<1.e-8 &&
              std::abs(scaled.helix_r-t.helix_r)<1.e-6, "Common resolution scale");
        Check(!scaled.FitChi2(clusters,0.) && !scaled.fitted && std::isnan(scaled.chi2) &&
              scaled.ndf==0 && std::abs(scaled.helix_r-t.helix_r)<1.e-6,"Invalid sigma");
        seed.clusterIndices.resize(2);
        Check(!seed.FitChi2(clusters) && !seed.fitted,"Insufficient constraints");
    }
}

void CheckSecondarySearch()
{
    TPCAnalysisManager manager("hough");
    TPCEvent event;
    // A beam-axis track and two displaced arcs with opposite senses.
    // Interleave their layers so indices in the leftover list differ from event indices.
    for (int layer=2; layer<=30; ++layer) {
        const double rho = lamps_pad::layerRadius(layer);
        const double phi = std::asin(rho/1400.);
        event.hits.push_back({3,layer,1,-rho*std::cos(phi),rho*std::sin(phi),-300.+phi*140.,1.});
        if (rho<=205. || rho>=315. || layer==14) continue;
        const double angle = std::acos((rho*rho-260.*260.-55.*55.)/(2.*260.*55.));
        for (int sign : {-1,1}) {
            event.hits.push_back({1,layer,sign,260.+55.*std::cos(angle),sign*55.*std::sin(angle),
                                  sign*(250.-.3*55.*angle),1.});
        }
    }
    TPCEvent primary = event;
    manager.secondarySearch.enabled = false;
    manager.Process(primary);
    Check(primary.tracks.size()==1 && primary.tracks[0].patternflag==1,"Expected one primary Hough seed");
    manager.secondarySearch.enabled = true;
    manager.Process(event);
    Check(event.tracks.size()==3,"Missing displaced arcs");
    Check(event.tracks[0].clusterIndices==primary.tracks[0].clusterIndices &&
          event.tracks[0].helix_r==primary.tracks[0].helix_r,"Secondary pass changed primary track");
    for (int i : {1,2}) {
        const auto& track = event.tracks[i];
        Check(track.method=="secondaryHough" && track.patternflag==2 && track.fitted &&
              track.clusterIndices.size()==9 && std::abs(track.helix_cx-260.)<1.e-5 &&
              std::abs(track.helix_r-55.)<1.e-5,"Incorrect free-circle fit");
        for (int c : track.clusterIndices)
            Check(primary.clusterTrack.at(c)==-1 && event.clusterTrack.at(c)==i,"Reused primary cluster");
    }
    Check(event.tracks[1].sense==-event.tracks[2].sense,"Wrong secondary arc direction");
    manager.secondarySearch.Run(event.clusters,event.tracks,manager.recognition.options);
    Check(event.tracks.size()==3,"Secondary pass reused assigned clusters");
}

void CheckPropagationSearch()
{
    TPCAnalysisManager manager("hough");
    manager.secondarySearch.enabled=false;
    TPCEvent event;
    // One compatible pad beyond the layer gap allowed for pattern recognition.
    for (int layer=2; layer<=30; ++layer) {
        if (layer>22 && layer<30) continue;
        const double rho=lamps_pad::layerRadius(layer), phi=std::asin(rho/1400.);
        event.hits.push_back({3,layer,1,-rho*std::cos(phi),rho*std::sin(phi),-300.+phi*140.,1.});
    }
    manager.Process(event);
    const int extra=event.hitCluster.back();
    Check(event.tracks.size()==1 && event.tracks[0].fitted && event.clusterTrack[extra]==-1,
          "Propagation should default to off");
    manager.finalization.propagationSearch=true;
    manager.Process(event);
    Check(event.tracks.size()==1 && event.tracks[0].fitted && event.clusterTrack[extra]==0 &&
          event.trackNClusters[0]==22 && event.tracks[0].ndf==39 &&
          event.tracks[0].patternflag==1,"Propagation should extend the original fitted track");
    manager.finalization.propagationSearch=false;
    manager.Process(event);
    Check(event.clusterTrack[extra]==-1 && event.trackNClusters[0]==21,"Propagation toggle");
}

void CheckDriftIntervals()
{
    using pad_view::detail::DriftStudy;
    Check(DriftStudy::Interval(0.)==0 && DriftStudy::Interval(199.99)==0 &&
          DriftStudy::Interval(200.)==1 && DriftStudy::Interval(1200.)==5 &&
          DriftStudy::Interval(1200.1)==-1,"Drift interval edges");
    namespace fs=std::filesystem;
    const auto stamp=std::chrono::steady_clock::now().time_since_epoch().count();
    const auto file=fs::temp_directory_path()/("drift-test-"+std::to_string(stamp)+".root");
    {
        TFile out(file.c_str(),"CREATE");
        TTree tree("tree","drift intervals");
        int id=0;
        double readout=-500.;
        std::vector<int> ids{11}, pdg{2212}, sector{5,5}, layer{0,0}, row{-1,1};
        std::vector<int> offsets{0,1,2}, owners{11,11}, electrons{3,1};
        std::vector<double> x{-1.75,1.75}, y{110.,110.}, z(2), energy{3.,1.};
        tree.Branch("eventID",&id);
        tree.Branch("TPCReadoutZ",&readout);
        tree.Branch("G4TrackID",&ids);
        tree.Branch("G4TrackPDG",&pdg);
        tree.Branch("SmearedTPCsector",&sector);
        tree.Branch("SmearedTPClayer",&layer);
        tree.Branch("SmearedTPCrow",&row);
        tree.Branch("SmearedTPCx",&x);
        tree.Branch("SmearedTPCy",&y);
        tree.Branch("SmearedTPCz",&z);
        tree.Branch("SmearedTPCedep",&energy);
        tree.Branch("SmearedTPCownerOffset",&offsets);
        tree.Branch("SmearedTPCownerTrackID",&owners);
        tree.Branch("SmearedTPCownerNElectrons",&electrons);
        tree.Branch("SmearedTPCnElectrons",&electrons);
        for (;id<=1000;++id) {
            z[0]=z[1]=readout+(id<750 ? 150. : 650.);
            tree.Fill();
        }
        tree.Write();
    }
    pad_view::detail::Inspector view;
    view.file=file.string();
    view.prefix="auto";
    view.Read(0);
    DriftStudy study(0,view);
    Check(study.end==1000 && study.perBin==250 && study.bins[0].available==750 &&
          study.bins[3].available==250 && study.bins[1].used==0,"Match nonempty drift samples");
    for (int i:{0,3}) {
        const auto& b=study.bins[i];
        Check(b.used==250 && b.counts.GetEntries()==500 && b.mean.GetEntries()==500 &&
              b.sumPeak==187.5,"Draw whole clusters without losing pads");
    }
    DriftStudy last(1000,view);
    Check(last.end==1001 && last.bins[3].used==1,"Last partial drift block");
    fs::remove(file);
}

void CheckIO()
{
    namespace fs = std::filesystem;
    const auto id = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = fs::temp_directory_path()/("tracking-test-"+std::to_string(id));
    Check(fs::create_directory(dir),"Cannot create test directory");
    const auto input = (dir/"sample.root").string();
    const auto output = (dir/"sample_tracked.root").string();
    {
        TFile f(input.c_str(),"CREATE");
        int id=42;
        std::vector<double> x,y,z,w;
        std::vector<int> sector,layer,row;
        TTree tree("tree","TPC");
        tree.Branch("eventID",&id,"eventID/I");
        tree.Branch("TPCx",&x);
        tree.Branch("TPCy",&y);
        tree.Branch("TPCz",&z);
        tree.Branch("TPCedep",&w);
        tree.Branch("TPCsector",&sector);
        tree.Branch("TPClayer",&layer);
        tree.Branch("TPCrow",&row);
        std::string mode = "mixed";
        Long64_t seed = 345315;
        std::vector<int> generated{5}, ids{5,8,11}, parents{0,5,5};
        std::vector<int> primary{5,5,5}, pdg{-211,11,13};
        std::vector<std::string> process{"primary","hIoni","Decay"};
        std::vector<double> px{.25,.15,.1};
        std::vector<int> offset, contributors, electrons;
        tree.Branch("genMode",&mode);
        tree.Branch("genSeed",&seed);
        tree.Branch("genTrackID",&generated);
        tree.Branch("G4TrackID",&ids);
        tree.Branch("G4TrackParentID",&parents);
        tree.Branch("G4TrackPrimaryID",&primary);
        tree.Branch("G4TrackPDG",&pdg);
        tree.Branch("G4TrackCreatorProcess",&process);
        tree.Branch("G4TrackPx",&px);
        tree.Branch("TPCrawX",&x);
        tree.Branch("TPCrawY",&y);
        tree.Branch("TPCrawZ",&z);
        std::vector<int> detector{0,1}, segment{1,2}, tofID{5,11};
        std::vector<double> tofX{20.,30.}, tofY{700.,420.}, tofZ{50.,930.};
        std::vector<double> time{4.,6.}, deposit{1.e6,2.e6};
        tree.Branch("TOFDetector",&detector);
        tree.Branch("TOFSegment",&segment);
        tree.Branch("TOFTrackID",&tofID);
        tree.Branch("TOFX",&tofX);
        tree.Branch("TOFY",&tofY);
        tree.Branch("TOFZ",&tofZ);
        tree.Branch("TOFTime",&time);
        tree.Branch("TOFEdep",&deposit);
        tree.Branch("SmearedTPCx",&x);
        tree.Branch("SmearedTPCy",&y);
        tree.Branch("SmearedTPCz",&z);
        tree.Branch("SmearedTPCedep",&w);
        tree.Branch("SmearedTPCsector",&sector);
        tree.Branch("SmearedTPClayer",&layer);
        tree.Branch("SmearedTPCrow",&row);
        tree.Branch("SmearedTPCownerOffset",&offset);
        tree.Branch("SmearedTPCownerTrackID",&contributors);
        tree.Branch("SmearedTPCownerNElectrons",&electrons);
        tree.Branch("SmearedTPCnElectrons",&electrons);
        auto fill = [&] {
            offset.resize(x.size()+1);
            for (size_t i=0; i<offset.size(); ++i) offset[i] = i;
            contributors.assign(x.size(),11);
            electrons.assign(x.size(),10);
            if (!x.empty()) contributors[0] = 5;
            // In event 43 the secondary proton wins the cross-sector cluster 15 to 10.
            if (id==43) {
                pdg[2]=2212;
                electrons[1]=15;
            }
            tree.Fill();
            pdg[2]=13;
        };
        fill();
        ++id;
        for (auto hit : {Pad(lastSector,0,firstEdge,3),Pad(1,0,-firstEdge,5)}) {
            x.push_back(hit.x); y.push_back(hit.y); z.push_back(hit.z); w.push_back(hit.edep);
            sector.push_back(hit.sector); layer.push_back(hit.layer); row.push_back(hit.row);
        }
        fill();
        ++id;
        x.clear(); y.clear(); z.clear(); w.clear();
        sector.clear(); layer.clear(); row.clear();
        for (int l=2; l<32; ++l) {
            const double a = std::asin(lamps_pad::layerRadius(l)/1400.);
            x.push_back(700.*std::sin(2.*a));
            y.push_back(700.*(1.-std::cos(2.*a)));
            z.push_back(-250.+560.*a+0.5*std::sin(l));
            w.push_back(10.);
            sector.push_back(7); layer.push_back(l); row.push_back(1);
        }
        fill();
        // Exceed the read-ahead window and vary both worker and main-thread data.
        for (int i=1; i<=10; ++i) {
            ++id;
            ++seed;
            ++time[0];
            for (auto& value : z) value+=1.;
            fill();
        }
        tree.Write();
    }
    TPCAnalysisManager manager;
    manager.fit.resolution=0.;
    bool invalid=false;
    try { manager.Run(input); } catch (const std::invalid_argument&) { invalid=true; }
    Check(invalid && !fs::exists(output),"Invalid resolution should not produce a file");
    manager.fit.resolution=2.;
    Check(manager.workers==10,"Default tracking worker count");
    manager.workers=0;
    invalid=false;
    try { manager.Run(input); } catch (const std::invalid_argument&) { invalid=true; }
    Check(invalid && !fs::exists(output),"Invalid worker count");
    manager.workers=4;
    manager.clustering.maxZSpan=-1.;
    invalid=false;
    try { manager.Run(input); } catch (const std::invalid_argument&) { invalid=true; }
    Check(invalid && !fs::exists(output),"Worker error should discard incomplete output");
    manager.clustering.maxZSpan=15.;
    int loads=0;
    auto cached=tpc_view::Buffered([&](Long64_t entry) {
        ++loads;
        tpc_view::Event e;
        e.entry=entry;
        return e;
    },2);
    Check(loads==0 && cached(1).entry==1 && loads==1,"Display must load on demand");
    cached(2); cached(1); cached(3); cached(1);
    Check(loads==3 && cached(2).entry==2 && loads==4,"Least recently viewed entry should be evicted");
    tpc_view::Preview(input,manager,"auto",2,0,2);
    Check(tpc_view::view.event.entry==2 && !tpc_view::view.event.initial.empty(),"Live fit missing");
    tpc_view::Refit();
    tpc_view::Propagate();
    Check(tpc_view::PropagationCanvas() && tpc_view::propagationEntry==2,"Live propagation missing");
    tpc_view::Move(0,1);
    Check(tpc_view::propagationEntry==3,"Propagation did not follow event navigation");
    Check(tpc_view::RefitCanvas() && tpc_view::refitEntry==3,"Refit did not follow navigation");
    tpc_view::Move(0,-1);
    Check(tpc_view::refitEntry==2 && !fs::exists(output),"Preview should not create tracking files");
    tpc_view::Move(0,-1);
    Check(tpc_view::view.selected==-1 && tpc_view::propagationEntry==1,
          "Propagation must clear a stale track when there are no fits");
    tpc_view::Move(0,1);
    Check(tpc_view::propagationEntry==2 && tpc_view::propagationIndex==0,
          "Propagation must restore the selection after an empty event");
    tpc_view::view={};
    manager.Run(input,output);
    const auto serial=(dir/"serial.root").string();
    manager.fit.resolution=1.;
    manager.energyLoss.enabled=true;
    manager.workers=1;
    manager.Run(input,serial);
    {
        TFile f(output.c_str());
        TFile reference(serial.c_str());
        TTreeReader r("tree",&f);
        TTreeReader single("tree",&reference);
        TTreeReaderValue<std::vector<double>> serialFit(single,"helix_z0"), fitZ(r,"helix_z0"),
            rawZ(r,"TPCrawZ"), hitZ(r,"hitZ"), tofTime(r,"TOFTime");
        TTreeReaderValue<int> event(r,"eventID"), count(r,"nClusters");
        TTreeReaderValue<std::vector<int>> owners(r,"clusterTrack"), members(r,"hitCluster");
        TTreeReaderValue<std::vector<int>> fitted(r,"trackFitted"), ndf(r,"trackNdf");
        TTreeReaderValue<std::vector<double>> seed(r,"trackSeedChi2"), chi2(r,"trackChi2"),
            unscaled(single,"trackChi2");
        TTreeReaderValue<std::vector<int>> passes(r,"trackFitIterations"), stable(r,"trackFitConverged");
        TTreeReaderValue<std::vector<double>> pullXY(r,"clusterPullXY"),pullZ(r,"clusterPullZ"),
            contribution(r,"clusterChi2"),pValue(r,"trackPValue"),reduced(r,"trackChi2Ndf");
        TPCKalmanReader on(single), off(r);
        TTreeReaderValue<std::vector<double>> loss(single,"trackKalmanLoss"),
            kpx(single,"trackKalmanPx"),kpy(single,"trackKalmanPy"),kpz(single,"trackKalmanPz");
        Check(TPCKalmanReader::FieldMatches(reference,1.) &&
              !TPCKalmanReader::FieldMatches(reference,2.),"Kalman field validation");
        const auto options=TPCFitOptions::FromMetadata(f.Get<TNamed>("tracking")->GetTitle());
        Check(options.adaptive && options.resolution==2. && options.readoutZ==-600.,"Model metadata");
        TTreeReaderValue<std::string> mode(r,"genMode");
        TTreeReaderValue<Long64_t> genSeed(r,"genSeed");
        TTreeReaderValue<std::vector<int>> gen(r,"genTrackID"), truth(r,"G4TrackID"),
            parent(r,"G4TrackParentID"), winner(r,"trackClusterOwnerID");
        TTreeReaderValue<std::vector<double>> px(r,"G4TrackPx"), purity(r,"trackClusterPurity"),
            efficiency(r,"trackClusterEfficiency");
        Check(r.Next() && *event==42 && *count==0 && owners->empty(),"Empty event IO");
        Check(*mode=="mixed" && *genSeed==345315 && *gen==std::vector<int>{5} &&
              *truth==std::vector<int>{5,11} && parent->at(1)==5 && purity->empty(),
              "Keep the primary and its decay daughter even without pad hits");
        Check(r.Next() && *event==43 && *count==1 && owners->at(0)==-1 &&
              members->size()==2 && members->at(0)==0 && members->at(1)==0, "Cluster links");
        Check(std::isnan(pullXY->at(0)) && std::isnan(pullZ->at(0)) &&
              std::isnan(contribution->at(0)) && pValue->empty(),"Unassigned cluster diagnostics");
        Check(r.Next() && *event==44 && fitted->size()==1 && fitted->at(0)==1 &&
              ndf->at(0)==55 && chi2->at(0)>0. && chi2->at(0)<seed->at(0) &&
              passes->at(0)>0 && stable->at(0), "Saved fit and weight convergence");
        double sum=0.;
        for (int i=0; i<*count; ++i) {
            if (owners->at(i)<0) continue;
            const double term=std::pow(pullXY->at(i),2)+std::pow(pullZ->at(i),2);
            Check(std::abs(contribution->at(i)-term)<1.e-12,"Cluster contribution");
            sum+=term;
        }
        Check(std::abs(sum-chi2->at(0))<1.e-7 && reduced->at(0)==chi2->at(0)/55. &&
              pValue->at(0)==TMath::Prob(chi2->at(0),55),"Stored pulls and probability");
        Check(*truth==std::vector<int>{5,11} && parent->at(1)==5 && px->at(1)==.1 &&
              winner->at(0)==11 && std::abs(purity->at(0)-29./30.)<1.e-12 &&
              efficiency->at(0)==1.,"Secondary track truth and cluster quality");
        Check(single.SetEntry(2)==TTreeReader::kEntryValid && *fitZ==*serialFit,"Parallel helix fit");
        Check(off.Status(0)==TPCKalmanResult::Disabled && std::isnan(off.Momentum(0)) &&
              on.Status(0)==TPCKalmanResult::Success && loss->at(0)>0. &&
              std::abs(on.Momentum(0)-std::hypot(kpx->at(0),kpy->at(0),kpz->at(0)))<1.e-10,
              "Kalman momentum branch and status");
        Check(std::abs(unscaled->at(0)-4.*chi2->at(0))<1.e-9,"Saved chi2 scaling");
        for (int i=1; i<=10; ++i) {
            Check(r.Next() && single.Next() && *event==44+i && *genSeed==345315+i &&
                  *hitZ==*rawZ && tofTime->at(0)==4.+i && *fitZ==*serialFit,
                  "Read-ahead mixed events or changed fitted tracks");
        }
        Check(!r.Next() && !single.Next(),"Extra event");
    }
    fs::remove(serial);
    bool refused=false;
    try { manager.Run(input,input); } catch (const std::runtime_error&) { refused=true; }
    Check(refused, "Input overwrite");
    fs::remove(input);
    const auto saved = tpc_view::Load(output,2,"");
    Check(saved.id==44 && saved.tracks.size()==1 && saved.tracks[0].status=="Stored fit" &&
          saved.tracks[0].points.size()==30 && saved.hasRaw && saved.rx==saved.x &&
          saved.ry==saved.y && saved.tof.count[0]==1 && saved.tof.count[1]==1 &&
          saved.tof.hits.at(1).track==11,"Stored event display without simulation");
    // Make two extra measurements directly on the saved helix beyond the endpoint.
    auto extended=saved;
    const tpc_view::Propagation baseline(saved,0,{},false);
    Check(baseline.matches.empty(),"Propagation must exclude the selected track");
    const auto& helix=baseline.track;
    for (int owner:{-1,1}) {
        const auto p=helix.PositionAt(helix.length+20.+10.*owner);
        extended.cx.push_back(p.X()); extended.cy.push_back(p.Y()); extended.cz.push_back(p.Z());
        extended.clusterLayer.push_back(32);
        extended.owner.push_back(owner);
    }
    const auto owners=extended.owner;
    const tpc_view::Propagation free(extended,0,{},false),all(extended,0,{},true);
    Check(free.matches.size()==1 && free.matches.front().score<1.e-8 &&
          all.matches.size()==2 && all.freeCount==1 && extended.owner==owners &&
          all.Report(extended,0).find("1 on other tracks")!=std::string::npos,
          "Saved propagation should preserve assignments and report compatible clusters");
    const auto& votes=saved.votes.at(0);
    const auto& lead=votes.contributors.at(0);
    Check(votes.clusterID==11 && votes.electronID==11 && votes.contributors.size()==2 &&
          lead.id==11 && lead.clusters==29 && lead.electrons==290 && lead.parent==5 &&
          lead.process=="Decay" && votes.contributors[1].electrons==10 &&
          votes.owner.size()==30 && votes.layer.size()==30,"Stored vote breakdown");
    pad_view::detail::Inspector inspector;
    inspector.file=output;
    inspector.Read(2);
    Check(inspector.hasRaw && inspector.rawZ==saved.z && inspector.mcLinks &&
          inspector.padTracks.at(1)==std::vector<int>{11} && inspector.tof.hits.size()==2,
          "Stored cluster diagnostics without simulation");
    inspector.policy.crossSectors=true;
    pad_view::detail::ChargeSample sample(0,inspector);
    Check(sample.end==13 && sample.IsProton(1,0) && !sample.IsProton(2,0) &&
          sample.counts.GetEntries()==2 && sample.mean.GetEntries()==2 &&
          sample.counts.GetBinContent(sample.counts.FindBin(0.,1.))==0,
          "Only the two pads of the proton-owned cluster enter the charge map and mean");
    inspector.policy.crossSectors=false;
    pad_view::detail::ChargeSample separate(0,inspector);
    Check(separate.IsProton(1,0)!=separate.IsProton(1,1) &&
          separate.counts.GetEntries()==0 && separate.mean.GetEntries()==0,
          "Splitting the pair separates the proton and pion and excludes single pads");
    fs::remove(output);
    fs::remove(dir);
}
}

int TrackingTest()
{
    using namespace TrackingChecks;
    try {
        CheckPadBins();
        CheckClustering();
        CheckChargeSharing();
        CheckDriftIntervals();
        CheckClusterStudy();
        CheckRepeatedLayers();
        CheckPatterns();
        CheckTruncatedLoss();
        CheckFit();
        CheckSecondarySearch();
        CheckPropagationSearch();
        CheckIO();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
