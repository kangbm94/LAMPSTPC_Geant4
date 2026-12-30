# LAMPSMC

LAMPSMC simulates the LAMPS detector with Geant4 and writes generator and detector data to a ROOT tree.

The [Analyzer](Analyzer/README.md) reads this ROOT file, clusters TPC pad hits and fits particle tracks. It saves the reconstructed tracks in a separate ROOT file for [event display and performance studies](#tpc-tracking-display-and-performance), including tracking efficiency, momentum resolution and track purity.

## 1. How to compile

Requires CMake 3.16+, C++17, Geant4 11.5+ with physics datasets, and ROOT 6 with Geom.

Use the datasets for the Geant4 installation selected by CMake. If a versioned dataset path from another installation is still set, LAMPSMC uses the matching version under `GEANT4_DATA_DIR` when available. This applies only to the running simulation.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$(geant4-config --prefix);${ROOTSYS:-$(root-config --prefix)}"
cmake --build build --parallel
```

The [Analyzer](Analyzer/README.md) has a separate C++17 and ROOT 6 build.
Its GenFit support requires Eigen3 and ROOT Eve. To build without GenFit,
add `-DLAMPS_WITH_GENFIT=OFF` to the Analyzer configuration command.
From the same project root, compile the tracking, display and analysis programs.

```sh
cmake -S Analyzer -B Analyzer/build -DCMAKE_BUILD_TYPE=Release
cmake --build Analyzer/build --parallel
```

CMake puts the compiled programs in `Analyzer/bin/`. The Geant4 build links
`build/Analyzer` to the project’s `Analyzer/` directory, so the following commands also
work from `build/`. The simulation target builds only `LAMPSMC`.

## 2. How to execute

From the project root, check the configuration and run one event.

```sh
cd build
./LAMPSMC --check-config
echo '/run/beamOn 1' > one.mac
./LAMPSMC -m one.mac -f first.root
```

The event is in the `tree` object of `Out/first.root`. The default output is `Out/Out.root`. Choose a fresh filename for each run because existing files are overwritten.

CMake links `build/param` to `../param`. Parameter edits take effect on the next run.

The default transport physics includes EM Option 4, particle decay, hadronic elastic scattering, FTFP_BERT hadronic inelastic reactions, stopping and capture at rest, and ion reactions through `G4IonPhysics`. The constructors are registered in [LAMPSPhysicsManager.cc](src/LAMPSPhysicsManager.cc).

The default `param/config.conf` selects `GEOM`, `GENERATOR`, and `FIELD` files. Paths in a configuration are relative to that file. In `param/generator.param`, choose `Mode pion` for π⁺ and π⁻ (default), `Mode proton` for protons, or `Mode mixed` for both. All three generate 10–19 isotropic primaries per event at 0.1–1 GeV/c. Mixed events always contain at least one proton and one pion. On average, 50% of tracks are protons, 25% π⁺ and 25% π⁻.

The default thin sampling surfaces can produce too little ionization for smeared TPC hits. For electron diffusion and tracking, use the full pad layers in `param/tpc-sampling.conf`. From `build/`, use the one-event macro above or the supplied 10,000-event macro.

```sh
./LAMPSMC -c param/tpc-sampling.conf -m one.mac -r 42 -f layers.root
./LAMPSMC -c param/mixed.conf -m one.mac -f mixed.root
./LAMPSMC -c param/mixed_ions.conf -m one.mac -f mixed_ions.root
./LAMPSMC -c param/tpc-sampling.conf -m run.mac -f pions.root
./LAMPSMC -u qt -f interactive.root   # interactive display
```

### Pions, protons and light ions

`param/mixed_ions.conf` uses full pad layers and electron diffusion. Each event has a uniformly sampled count of 10–30 isotropic primaries. Each track independently selects one of nine species with probability 1/9. Momentum magnitudes are uniform within the indicated ranges.

| Species | Momentum range |
|---|---|
| π⁺, π⁻ | 0.05–0.5 GeV/c |
| p | 0.1–1 GeV/c |
| d, t, ³He, ⁴He, ⁶Li, ⁷Li | 0.05–0.5 GeV/c per nucleon |

`genPx`, `genPy` and `genPz` store the total momentum components in GeV/c. Divide the magnitude by the ion mass number A to recover momentum per nucleon.

Ion events can exceed the legacy limit of 300 target hits. The `TargetPDG`, `TargetTrackID`, `TargetX/Y/Z` (mm) and `TargetPx/Py/Pz` (GeV/c) vectors store all target steps. The legacy `QMDB` arrays retain the first 300 steps in their original units.

### Export detector geometry for GenFit

After building `LAMPSMC`, run the [ROOT macro](ExportLAMPSGeometry.C) from the project root or `build/`. It calls the Geant4 exporter without generating events.

```sh
root -l -b -q ExportLAMPSGeometry.C
root -l -b -q 'ExportLAMPSGeometry.C("myGeometry.root","param/mixed.conf")'
```

The default uses `param/tpc-sampling.conf` and writes `param/Geometry/LAMPSGeometry.root`. If that file exists, the macro adds a numbered suffix such as `_1.root`. An explicit output filename must be new. To use a new export, set `GenfitGeometry` in [tracking.param](Analyzer/param/tracking.param) or pass `--set TRACKING.GenfitGeometry=FILE` to the Analyzer.

### TPC tracking, display and performance

Run Analyzer from `build/`. GenFit uses the bundled [detector geometry](param/Geometry/LAMPSGeometry.root) for the full pad-layer samples above. Check the tracker configuration before running.

```sh
Analyzer/bin/TPCTrack --check-config
```

For the pion sample, `ClusterDisplay` reads the Geant4 file directly. `TPCTrack` reads the same file and writes `Analyzer/out/TPCTrack/pions_tracked.root`. This file includes the reconstructed clusters and tracks, generator information and MC truth matches. Both `EventDisplay` and `TPCPerformance` read the tracked file.

```sh
Analyzer/bin/ClusterDisplay Out/pions.root
Analyzer/bin/TPCTrack Out/pions.root
Analyzer/bin/EventDisplay Analyzer/out/TPCTrack/pions_tracked.root --entry 0 --track 0
Analyzer/bin/TPCPerformance Analyzer/out/TPCTrack/pions_tracked.root
```

Each program writes to `Analyzer/out/<program>/`. Add `--batch` to a display command to save a PNG, or `--interactive` to `TPCTrack` for a live preview. Use `--where ambiguous` with `EventDisplay` to inspect tracks with unresolved ownership.

[Analyzer/param/default.conf](Analyzer/param/default.conf) selects the analysis settings. To use the P20 Kalman filter for one run, override the default GenFit correction.

```sh
Analyzer/bin/TPCTrack Out/mixed.root -o mixed_kf.root --set TRACKING.EnergyLossCorrection=kalman
```

For a small pion and proton example, run `./Analyzer/generate_examples.sh 5`. See the [Analyzer guide](Analyzer/README.md) for commands and configuration, and the [tracking manual](docs/LAMPSTPCTracking/LAMPSTPCTracking.pdf) for reconstruction methods and performance studies.

### Ξ⁻ and anti-Ξ⁺ production
This generator is intended to test the performance for the in-flight decay originated tracks.
Use `param/xi.conf` for a secondary-track study with full pad layers and electron diffusion. `Mode xi` generates one unpolarized Ξ⁻ and anti-Ξ⁺ at the target. Each has momentum 1 GeV/c in the laboratory. The direction is isotropic and the two momenta are opposite. Geant4 transports both particles and samples their decay channels, including neutral Λ decays.

From `build/`, run a sample through simulation, tracking and cascade reconstruction.

```sh
echo '/run/beamOn 500' > xi.mac
./LAMPSMC -c param/xi.conf -m xi.mac -f xi.root
Analyzer/bin/TPCTrack Out/xi.root
Analyzer/bin/ReconstructXi Analyzer/out/TPCTrack/xi_tracked.root
Analyzer/bin/DisplayXi Analyzer/out/ReconstructXi/xi_tracked_xi.root
```

The [cascade analysis](Analyzer/README.md#cascade-reconstruction) uses fitted TPC tracks. Its `daughters` tree includes charged daughters that missed the TPC. The display compares generated and reconstructed vertices and daughter identities.

## 3. Geometry

A solenoid provides an axial magnetic field around the time projection chamber (TPC). The barrel (BTOF) and forward (FTOF) scintillators measure time of flight. See the [Geant4 manual](docs/LAMPSGeant4/LAMPSGeant4.pdf) for the layout, pad structure, and detector dimensions.

To explore the TPC pads, run `root -l LAMPSPadLookup.C` from the project root. Click a point on the full plane to highlight its sector, layer and signed row. Click the detail view to inspect nearby pads. No event file or simulation build is required.

The viewer, simulation and tracker use [the same pad geometry](include/LAMPSPadGeometry.hh). The simulation and tracker can build and run without the viewer.

## 4. Hit treatment

- **TPC** records charged steps as raw hits. Deposits on the same pad within the configured Z span form a pad hit with an energy-weighted Z position. ROOT stores both original and smeared hits.
- **Diffusion** defaults to `electrons` mode. Ionization electrons diffuse individually before pad grouping. The minimum count per smeared pad hit is zero by default. Use `single` to smear each raw hit once.
- **TOF** combines charged deposits by track and scintillator bar. Daughters born in the same bar contribute to the parent hit. Independent tracks remain separate. Hit time and position are energy-weighted averages.
- **Offline clustering** runs in Analyzer. It links hits on the same or adjacent pads in one layer when their Z difference is at most 15 mm by default. Each connected group forms one cluster, even if its full Z span is larger.

### Geant4 truth in electron mode

For smeared pad hit `i`, read entries from `SmearedTPCownerOffset[i]` up to, but excluding, `SmearedTPCownerOffset[i+1]` in the following two vectors.

- `SmearedTPCownerTrackID` identifies the Geant4 track that deposited the energy.
- `SmearedTPCownerNElectrons` counts its collected electrons on this pad hit, summed over all contributing raw steps.

Each track appears once per pad hit. The counts sum to `SmearedTPCnElectrons[i]`. The offsets contain one more element than the number of retained pad hits, including a single zero for an empty event. Geant4 stores all contributors and leaves voting to offline analysis.

Match the depositing ID to a value in `G4TrackID` within the same event. Use that row in the parallel vectors below. The table includes neutral tracks so ancestry survives neutral intermediates.

| ROOT branches | At the production vertex, before transport |
|---|---|
| `G4TrackParentID`, `G4TrackPrimaryID` | Direct parent (0 for primaries) and original primary matching `genTrackID` (−1 if unknown) |
| `G4TrackPDG`, `G4TrackCharge` | PDG code and charge in units of e |
| `G4TrackPx`, `G4TrackPy`, `G4TrackPz` | Momentum components in GeV/c |
| `G4TrackKineticEnergy` | Kinetic energy in GeV |
| `G4TrackX`, `G4TrackY`, `G4TrackZ`, `G4TrackTime` | World position in mm and global time in ns |
| `G4TrackCreatorProcess` | Geant4 process name, `primary` or `unknown` |
