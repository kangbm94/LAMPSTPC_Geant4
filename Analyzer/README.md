# LAMPS Analyzer

Use the compiled programs in `bin/` to reconstruct TPC tracks, display events and measure performance.

The [tracking manual](../docs/LAMPSTPCTracking/LAMPSTPCTracking.pdf) describes the algorithms and performance studies in detail. Appendix A covers tracker usage, parameter defaults and ROOT output. Appendix B covers classes and APIs. See the [ROOT reference](ROOT.md) for macros and branch definitions.

## Build

Run all commands below from `Analyzer/`. The default build requires CMake 3.16+, C++17, Eigen3 and ROOT 6 with Minuit2, TreePlayer, graphics, Geom and Eve.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

For GenFit, `TPCTrack` and `RefitTPC` read `GenfitGeometry` from [tracking.param](param/tracking.param). The [bundled geometry](../param/Geometry/LAMPSGeometry.root) matches full pad-layer samples. For a different detector, export the matching geometry with `LAMPSMC --export-geometry` and update the parameter or use `--set TRACKING.GenfitGeometry=FILE`.

To build without GenFit, add `-DLAMPS_WITH_GENFIT=OFF` to the first CMake command and set `EnergyLossCorrection` to `kalman` or `off` in [tracking.param](param/tracking.param). These modes skip geometry export.

## Track and display an event

Start with an electron-mode simulation file such as `mixed.root`.

```sh
bin/TPCTrack --check-config
bin/TPCTrack ../build/Out/mixed.root
bin/EventDisplay out/TPCTrack/mixed_tracked.root --entry 0 --track 0
bin/TPCPerformance out/TPCTrack/mixed_tracked.root
```

- Use `--help` on any executable. Event entries and reconstructed track indices start at zero.
- Programs read [param/default.conf](param/default.conf). Use `-c FILE` for another configuration or `--set SECTION.Key=value` for one run. Match `FIELD.Bz` to the simulation.
- [visual.param](param/visual.param) keeps ROOT's default color palette. Select another with `Palette kRainBow` or use `--set VISUAL.Palette=kRainBow` for one run.
- Find results in `out/<program>/` and plots and tables in `out/<program>/figs/`. Use `-o NAME.root` for a fresh output filename or `-o NAME.png` to save a display snapshot.

GenFit combines calibrated dE/dx with available TOF measurements and tests light-ion hypotheses on positive tracks. Use `--set TRACKING.GenfitUseTOF=false` for dE/dx alone. For the ion sample, run `bin/TPCTrack ../build/Out/mixed_ions.root` and then `bin/TPCPerformance out/TPCTrack/mixed_ions_tracked.root --mode ion`. The default `elementary` mode omits ion curves. [Ion mode](ROOT.md#performance-modes) adds ion bands and separate efficiency and momentum resolution plots for each generated species. See [GenFit PID and stored trials](ROOT.md#genfit-momentum-at-the-beam-axis) for the d/⁴He comparison and fixed-PDG settings.

## Programs

| Executable | Input and purpose |
|---|---|
| `TPCTrack` | Reconstruct a Geant4 file. Add `--interactive` for a preview. |
| `EventDisplay` | Browse tracked events. Use `--where ambiguous` to inspect uncertain ownership. |
| `HitDisplay` | Compare raw and smeared Geant4 hits. Use `--track` with a Geant4 ID. |
| `ClusterDisplay` | Inspect pad hits and Z separations. Click **Charge** to see [proton pad charge sharing](ROOT.md#pad-charge-sharing). |
| `PadLookup` | Explore the pad plane without an input file. |
| `TPCPerformance` | Measure efficiency, momentum resolution, purity, [dE/dx separation](ROOT.md#protonpion-pid-separation) [TOF separation](ROOT.md#time-of-flight-separation) and [combined PID](ROOT.md#combined-pid) from tracked MC events. |
| `TPCPositionResolution` | Estimate cluster resolution from tracks and an optional refit. |
| `CheckTPCDiffusion` | Check electron diffusion in the Geant4 file. |
| `PropagateTPC` | Find clusters near a fitted track selected by `--entry` and `--track`. |
| `RefitTPC` | Apply cluster recovery to tracks produced with recovery disabled. |
| `DisplayRefitTPC` | Inspect added or removed clusters in a refit file. |
| `CompareTPCRefit` | Compare the original tracked file with its refit, in that order. |

### Cascade reconstruction
This is intended to test the performance of in-flight decay originated track.
| Executable | Input and purpose |
|---|---|
| `ReconstructXi` | Build Λ and Ξ candidates from tracked events. |
| `DisplayXi` | Open the reconstruction file to compare vertices and particle identities. |
| `XiEfficiency` | Measure reconstruction efficiency from a tracked Ξ sample. |
| `CompareXiHough` | Compare matched tracked files with secondary search off first and on second. |
