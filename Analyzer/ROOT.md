# ROOT macro and algorithm reference

For the compiled programs and their output locations, use the [Analyzer guide](README.md). Examples use compiled commands for tracking and performance analysis, and ROOT macros for interactive views and studies.

ROOT 6 runs the macros directly through Cling. Run the application macros in `Analyzer/exe/src/`. They share the core modules in `Analyzer/src/` and headers in `Analyzer/include/`. The display macros use `include/LoadAnalyzer.hh` to load their dependencies. ROOT reads them once per session, so restart ROOT after editing the sources. Use plain `.C` filenames without the ACLiC `+` suffix.

## Run the compiled tracker

From the Geant4 `build/` directory, use the compiled tracker for batch processing or live previews. Run the [build and geometry setup](README.md) first. Tracking output goes to `Analyzer/out/TPCTrack/`. Use a fresh output filename for each batch run.

```sh
Analyzer/bin/TPCTrack Out/pions.root --interactive
Analyzer/bin/TPCTrack Out/pions.root -o hough.root --workers 8 --set TRACKING.Method=hough --set TRACKING.Source=unsmeared --set TRACKING.Resolution=1.5
```

The first command opens a live preview. When `pions_tracked.root` already exists, the preview leaves it untouched. Otherwise it writes the tracked file and switches to saved events when processing finishes. The default pad source is `auto`, which selects smeared hits when available.

Each worker reconstructs one event at a time, including clustering, pattern recognition, fitting and truth matching. The main thread handles ROOT I/O and display updates. Output entries follow input order even when workers finish out of order. The worker count must be positive. Set it to `1` for serial execution or set `manager.workers` before calling `TPCAnalysisManager::Run` directly.

The first pass accepts `following`, `hough` or `hybrid`. Disable the independent secondary search for a first-pass-only comparison.

```sh
Analyzer/bin/TPCTrack Out/pions.root -o first_pass.root --set TRACKING.SecondarySearch=false
```

| Stage | `trackMethod` | `patternflag` |
|---|---|---|
| First pass, track following | `following` | 0 |
| First pass, beam-axis Hough | `hough` | 1 |
| Secondary search, free-circle Hough | `secondaryHough` | 2 |

Use `tpc_view::Filter("patternflag == 2")` to browse the additional tracks. The flag identifies the reconstruction stage. Geant4 parentage is determined separately during truth matching.

## Cluster recovery in TPCTrack

The default pass removes outlying clusters above a combined pull of 4 and refits the helix after each removal. The track retains at least the recognition minimum. Enable propagation to assign free clusters after removal. Only other tracks may claim a rejected cluster in that pass. Set these two switches in the `TRACKING` section.

| BadClusterRemoval | PropagationSearch | Operation |
|---|---|---|
| false | false | Keep the original fit |
| true | false | Remove outliers and refit (default) |
| false | true | Assign free clusters and refit |
| true | true | Remove outliers first, then assign free clusters |

```sh
Analyzer/bin/TPCTrack Out/mixed.root -o mixed_off.root --set TRACKING.BadClusterRemoval=false
Analyzer/bin/TPCTrack Out/mixed.root -o mixed_on.root --set TRACKING.PropagationSearch=true
Analyzer/bin/CompareTPCRefit Analyzer/out/TPCTrack/mixed_off.root Analyzer/out/TPCTrack/mixed_on.root
```

The `tracking` metadata records the switches. The `refit` object stores the pass description and prevents a second pass through `RefitTPC`.

## GenFit momentum at the beam axis

With `TRACKING.GenfitAbsPdg=0` and `TRACKING.GenfitIons=true`, positive tracks can be π⁺, p, d, t, ³He, ⁴He, ⁶Li or ⁷Li. Negative tracks retain the pion and antiproton hypotheses. The sign follows the measured curvature and field. No MC labels enter the choice. Missing or invalid dE/dx falls back to a pion.

The helix measures rigidity R = p/|Z|. Each hypothesis seeds GenFit at momentum |Z|R. The [calibrated dE/dx curves](#specific-energy-loss) predict the truncated signal at R. Its score is `[ln(measured / expected) / 0.11]²`. The width approximates the core of the log residuals.

With `TRACKING.GenfitUseTOF=true` (default), a [geometric TOF match](#time-of-flight-separation) adds timing information before the first fit. For mass m, let u = m/(|Z|R) and predict t = (L/c)√(1 + u²). Combine the configured time resolution with a provisional 4% relative rigidity uncertainty in quadrature, using 0.04 t u²/(1 + u²) for the latter's time contribution. The timing penalty is `4 ln(1 + pull²/4)`, where pull is the observed minus expected time divided by this combined uncertainty. Its slow growth limits the effect of mismatched hits. The score ranks hypotheses and has no p-value interpretation.

For positive tracks with ion hypotheses enabled, GenFit tests candidates within four score units of the minimum. If d or ⁴He qualifies, or the signal lies between their bands, both are tried. With only unit-charge hypotheses, GenFit tries the best PID choice. The successful trial minimizing PID score plus χ²/ndf wins. With missing timing, GenFit uses calibrated dE/dx alone and the combined PID stays unavailable. Use `--set TRACKING.GenfitUseTOF=false` to disable timing, for example for displaced vertices.

Set `TRACKING.GenfitIons=false` for the original pion/proton selection. A nonzero `GenfitAbsPdg` forces one species regardless of that switch. For example, use `--set TRACKING.GenfitAbsPdg=1000020040` for ⁴He. The full list is in [tracking.param](param/tracking.param). The separate P20 Kalman filter still assumes unit charge.

After fitting, GenFit propagates from the first fitted hit to closest approach to the line x = y = 0. The fitted trajectory determines z and the transverse distance of closest approach. No generator ID, vertex or momentum enters this operation. For displaced tracks, this reference can differ from the production vertex.

A failed proton, antiproton or ion fit gets one fresh attempt with the same hits and direction and a scaled momentum seed. `--set TRACKING.GenfitRetryScale=1` disables the default 1.5× retry. If all hypotheses fail, the nearest band sets the charge for the helix fallback. For GenFit inputs, `RefitTPC` takes the field and covariance from the input and the geometry, PID and retry settings from the current configuration.

| Track branch | Meaning |
|---|---|
| `genfitPdg`, `genfitCharge` | Selected signed PDG code and charge in units of e |
| `genfitPidPdg`, `genfitUsedTOF` | First hypothesis before fitting and whether its score used timing |
| `genfitTrialOffset` | Track i uses trial entries from offset[i] up to, excluding, offset[i+1] |
| `genfitTrialPdg`, `genfitTrialStatus`, `genfitTrialSeedScale` | Each tested species, final status and seed factor |
| `genfitTrialChi2Ndf`, `genfitTrialScore` | Reduced χ² and ranking score. A failed trial has a NaN score |
| `genfitInitialStatus`, `genfitStatus` | First and final result. 1 success, 0 no helix, −1 failed fit, −2 fit exception, −3 failed extrapolation |
| `genfitSeedScale` | Final seed factor. A value above 1 marks a retry |
| `genfitFirstP` | First fitted momentum magnitude in GeV/c before beam-axis propagation |
| `genfitX/Y/Z`, `genfitPx/Py/Pz` | Position (mm) and momentum (GeV/c) at closest approach in files marked `genfitReference=beamAxis`. Earlier files store the first measurement |

## Standalone P20 Kalman energy-loss correction

The compiled tracker defaults to GenFit. For the standalone P20 filter, use the following commands from `build/`.

```sh
Analyzer/bin/TPCTrack Out/mixed.root -o mixed_kalman.root --set TRACKING.EnergyLossCorrection=kalman
Analyzer/bin/TPCTrack Out/mixed.root -o mixed_extended_kalman.root --set TRACKING.EnergyLossCorrection=kalman --set TRACKING.PropagationSearch=true
Analyzer/bin/TPCPerformance Analyzer/out/TPCTrack/mixed_kalman.root
```

Use `FIELD.Bz` for the signed axial field (default 1 T) and `TRACKING.MassGeV` for the mass (default 0). Use the same field in tracking and performance estimation.

- **Mass hypothesis.** The filter assumes a singly charged hadron. A positive mass fixes the hypothesis for all tracks. For example, use `--set TRACKING.MassGeV=0.938272088` for a proton sample. With zero mass, choose the closer pion or proton P20 band in log dE/dx using the helix momentum. The band comparison uses `TRACKING.DEdxScale`. Missing dE/dx defaults to a pion. The transport uses the full mean loss. No truth information enters the filter.
- **Reference point.** After any cluster recovery, `TPCKalmanFilter` orders measurements by unwrapped helix arc and propagates backward toward the first measured plane. This assumes the stored track runs from the first to the last measurement in the particle's direction of travel. It does not infer a production vertex or correct for material upstream of the first measurement.
- **Transport.** The extended Kalman state contains the transverse normal offset, Z, relative heading, dip and signed inverse momentum. Each step queries `TPCGeometryManager::MaterialAt(position)` in detector mm. Backward transport restores the mean ionization loss using the relativistic energy relation. The covariance includes multiple scattering. Each cluster updates the two measured coordinates with the selected fit resolutions. The model follows the [PDG treatment of mean loss and multiple scattering](https://pdg.lbl.gov/2020/reviews/rpp2020-rev-passage-particles-matter.pdf). The stopping-power calculation limits βγ to 0.1–1000.
- **Materials.** The geometry manager currently returns P20 everywhere. The parameters come from Geant4 11.5 `G4Material` and `G4IonisParamMat` using the 80% argon and 20% methane recipe in `LAMPSTPC.cc`. Values are stored in the header so ROOT works without Geant4. Gas changes require updating these values. The model omits solid material, energy-loss fluctuations and field variations.

### Kalman results

The `tracking` metadata records `energyLoss=off` or `energyLoss=kalmanP20V1` with the field and mass setting. `RefitTPC` repeats the correction after cluster recovery. The existing helix, pulls, χ², p-values and cluster votes keep their original definitions. The display shows the corrected momentum as **KF** and draws the global helix.

| Tracked branch | Meaning |
|---|---|
| `trackKalmanStatus` | 0 disabled, 1 success, −1 missing fit, −2 invalid path, −3 invalid filter state |
| `trackKalmanP`, `trackKalmanSigmaP` | Momentum and linearized standard deviation at the first plane, GeV/c |
| `trackKalmanPx`, `trackKalmanPy`, `trackKalmanPz` | Momentum components in the stored track direction, GeV/c |
| `trackKalmanX`, `trackKalmanY`, `trackKalmanZ` | Filtered position at that plane, mm |
| `trackKalmanMass`, `trackKalmanLoss` | Assumed mass in GeV/c² and accumulated mean energy loss in GeV |

Unavailable values are NaN. For a successful correction, the performance estimator uses the corrected momentum for all matched charges and preserves `pHelix` for paired comparisons. Failed corrections, disabled runs and older files retain the helix momentum. Xi reconstruction uses the corrected magnitude with the helix direction at each candidate vertex. The saved mass hypothesis does not fix the Xi PID decision.

## Propagate a fitted track to TPC clusters

From `build/`, inspect a zero-based entry and fitted track index. The first call searches unassigned clusters. The second also includes clusters on other tracks to help inspect possible fragments.

```sh
root -l -b -q 'Analyzer/exe/src/PropagateTPC.C("Analyzer/out/TPCTrack/mixed_secondary.root",3801,14)'
root -l -b -q 'Analyzer/exe/src/PropagateTPC.C("Analyzer/out/TPCTrack/mixed_secondary.root",3801,14,true,400.,7.,12.)'
```

The last three arguments give the extension beyond each endpoint, XY tolerance and Z tolerance in mm. Path is signed 3D distance in fit order. Negative values precede the first fitted projection. Values above the measured track length follow the last one. A gap inside the measured span can also produce matches. The track column shows the current assignment, with −1 for free clusters.

`TPCHitPropagator::Find` projects each cluster onto the fitted transverse circle and selects the turn closest in Z within the allowed path. It accepts a score `hypot(dXY / xyTolerance, dZ / zTolerance) <= 1`. Here dZ is measured minus predicted Z. Multiple candidates may share a layer or compete for one cluster. The search ignores truth and keeps assignments and fits unchanged.

For layer predictions, call `propagator.Crossings(track, radiusMM)` to get positions and unit tangents at each crossing of a beam-axis cylinder, including the return arc. These are geometric predictions without pad coverage or Z cuts. The model assumes a uniform axial field and constant momentum. It omits scattering, energy loss and covariance transport.

Run `root -l -b -q 'Analyzer/tests/HitPropagationTest.C()'` to check both helix senses, turns, tangencies, path limits and cluster filtering.

### Compare a single refit pass

Start from a tracking file with pattern flags and no previous recovery pass. This example uses the helix momentum so the interpreted refit can run without GenFit. For files with a GenFit correction use the compiled `Analyzer/bin/RefitTPC`.

```sh
Analyzer/bin/TPCTrack Out/mixed.root -o mixed_secondary.root --set TRACKING.BadClusterRemoval=false --set TRACKING.EnergyLossCorrection=off
root -l -b -q 'Analyzer/exe/src/RefitTPC.C("Analyzer/out/TPCTrack/mixed_secondary.root","Out/mixed_refit.root")'
root -l -b -q 'Analyzer/exe/src/CompareTPCRefit.C("Analyzer/out/TPCTrack/mixed_secondary.root","Out/mixed_refit.root",1.)'
Analyzer/bin/TPCPerformance Out/mixed_refit.root
```

The optional refit arguments after the output are extension, XY tolerance and Z tolerance in mm (400, 7, 12), followed by `badClusterRemoval=true`, `maxClusterPull=4.` and `assign=false`. Assignment uses the latest fitted helix. Each free cluster goes to the lowest score, with the lower track index breaking ties. The pass orders additions by signed path and runs the existing χ² fit once per extended track. A failed fit or a path gap of at least half a turn leaves the last valid fit untouched. Track indices are preserved. Ownership votes and cluster quality are recomputed after fitting.

`CompareTPCRefit.C` takes the original file, refitted file and field in tesla. It needs embedded electron-mode truth. Outputs under `figs/<refitted-stem>_` include a comparison PNG and CSV, individual changed tracks and primary match changes. Momentum resolution is half the 16th-to-84th percentile range of (fitted − generated) / generated momentum. The paired plots show the fraction below each absolute error limit. A higher curve means more tracks within that limit. Secondary Hough means pattern flag 2 regardless of particle ancestry.

Run `root -l -b -q 'Analyzer/tests/ClusterRefitTest.C()'` to test competing claims, signed ordering, energy updates and rollback.

### Display a refitted track

Pick an entry and track index from `figs/mixed_refit_changed.csv`. From `build/`, compare the original and refitted trajectories at the same pad location.

```sh
root -l 'Analyzer/exe/src/DisplayRefitTPC.C("Out/mixed_refit.root",3801,14)'
```

The box on the event map marks the two 100 × 100 mm views. A gray ring marks the cluster before recovery. Green marks an addition and red marks a removal. The default focus is the first changed cluster by index. The optional fourth argument saves a figure, the fifth overrides the original file recorded in `beforeRefit`, and the sixth selects a specific changed cluster.

```sh
root -l -b -q 'Analyzer/exe/src/DisplayRefitTPC.C("Out/mixed_refit.root",3801,14,"figs/refit_3801.png","",376)'
```

For interactive pad inspection and the longitudinal plot, open `root -l 'Analyzer/exe/src/DisplayTPC.C("Out/mixed_refit.root",3801,14)'`.

## Cascade reconstruction

`ReconstructXi.C` reads a completed tracking file. It uses `TPCHelixTrack` for propagation, charge sign and momentum, and the tracker’s cluster-vote matching rules for the daughter study. The reconstruction code lives in `include/XiReconstruction.hh` and `src/XiReconstruction.cc`. Only the cascade macro loads it. From `build/`, run

```sh
root -l -b -q 'Analyzer/exe/src/ReconstructXi.C("Out/xi_tracked.root","Out/xi_candidates.root",1.0,10.,0.015,0.025)'
```

Arguments after the input are the output filename (default `<stem>_xi.root`), axial field in tesla, maximum distance of closest approach in mm, Λ and Ξ mass half-windows in GeV/c², and optional `pidAmbiguity`, `pidScale` and `baryonSearch`. Use the signed field from the simulation. To use the same algorithm in memory, pass the fitted tracks to `xi_reco::Reconstruct(event.tracks, bz)`.

Each fitted track gets a pion or proton hypothesis using its fitted momentum and `trackdEdx`. For each species, the score is `abs(ln(measured / (pidScale × P20 mean)))` with both losses in keV/cm. The lower score wins. If the scores differ by at most `pidAmbiguity` (default 0.25), both assignments remain possible. Increase this tolerance to keep more combinations. By default `XI.PidScale tracking` inherits `TRACKING.DEdxScale`. An explicit positive number overrides it for cascade reconstruction. Check it again after changes to the gas or hit selection.

The charge sign distinguishes particles and antiparticles. Below the proton reference range, the proton curve holds its value at βγ = 0.1. For an invalid dE/dx or a momentum outside the pion reference range, both hypotheses remain available. Geant4 identities enter only after reconstruction.

1. Extrapolate opposite-charge fitted helices with compatible proton and pion assignments to closest approach in 3D. The midpoint estimates the Λ or anti-Λ decay vertex.
2. For candidates within 15 MeV/c² of the Λ mass, extrapolate the neutral momentum backward to a distinct pion of the same sign as the first pion. Require positive Λ flight and at most 10 mm separation at each vertex. Combine the three measured four-momenta to reconstruct Ξ⁻ or anti-Ξ⁺.
3. Combine opposite Ξ candidates within 25 MeV/c² of the Ξ mass if their six track indices are distinct. The pair uses the momenta at the two decay vertices. The reconstructed pair momentum can differ from zero because of propagation in the field, material effects and fit errors.

These default cuts are starting values. The algorithm assumes unit charges and outward motion in a uniform axial field. It searches backward by at most half a turn or 2 m, allowing up to 15 mm forward from the first projection. The cascade code takes the magnitude at the stored reference point (beam-axis approach for current GenFit files, first measurement for the P20 filter). It adds no further material correction to the decay vertex. A displaced daughter may have a different production momentum.

A displaced proton or antiproton fit can start before the Λ decay. If the first Λ search fails the distance cut at the baryon's 15 mm forward limit, a second search extends along that helix to the smaller of its measured length and `baryonSearch` (default 100 mm). It requires an interior solution beyond 15 mm and a separation below half the ordinary cut. Set `baryonSearch` to zero to disable it. The retry uses the stored fit and requires `trackLength`. The `lambdas` and `cascades` trees record `vertexRetry` and `baryonPath` (signed path in mm from the first projection).

| Output | Content |
|---|---|
| `lambdas` | Opposite-charge hypotheses passing the vertex cut, before the Λ mass cut |
| `cascades` | Ξ candidates before the Ξ mass cut, both vertices, masses, distances, daughter indices and signed PDG code |
| `pairs` | Event-local cascade indices, invariant mass, total momentum magnitude and `truthMatched` |
| `daughters` | Generated charged Ξ and Λ decay daughters, production position, momentum, matched fit, `patternflag`, purity and relative momentum error |
| `massLambda`, `massXi`, `massAntiXi` | Candidate invariant-mass spectra |
| `efficiencyP`, `efficiencyR` | Daughter tracking efficiency versus production momentum and transverse production radius |

Use `eventID` with zero-based indices to join rows. `baryonIndex`, `pionIndex` and `bachelorIndex` refer to the original tracking vectors. The corresponding `baryonPID`, `pionPID` and `bachelorPID` values encode unavailable (0), pion (1), proton (2) or ambiguous (3). The file stores both PID settings. Candidate `truthID` is the Geant4 parent ID when all daughter assignments agree with the decay chain, or −1 otherwise. All combinations passing the cuts are retained, including possible split tracks and combinatorial background.

Truth matching follows candidate building. The efficiency denominator includes all charged daughters in the specified decay chains, including daughters outside acceptance. A daughter counts once if a fitted track has it as the cluster-vote owner. A miss has `recoIndex=-1`. Use the electron-mode sample from [the generator instructions](../README.md#ξ-and-anti-ξ-production) for this study.

### Cascade efficiency

Run the diagnostic in a fresh ROOT session from `build/`. Supply an electron-mode TPCTrack file with one generated Ξ⁻ and anti-Ξ⁺ per event. The second argument is the axial field in tesla.

```sh
root -l -b -q 'Analyzer/exe/src/XiEfficiency.C("Out/xi_tracked.root",1.0)'
```

The macro reruns the default cascade selection on stored fits. Its optional third argument sets `baryonSearch` in mm. It counts each generated parent and pair once, even when multiple candidates match. The angular efficiencies in `figs/xi_tracked_xi_efficiency.png` use charged chains as denominators. The pair requires both chains in the same event.

For displaced tracks, `d0Gen` in `daughters` and the CSV columns ending in `D0Gen` give the minimum transverse distance in mm from the beam axis to the generated helix extended in the uniform field. This differs from the daughter production radius. Use `OwnedLayers` to compare tracks with similar sampling. The CSV fields ending in `BestFitIndex`, `PatternFlag` and `DeltaPOverP` describe the fitted track selected by cluster votes before charge or PID cuts.

The companion CSV lists the last cut passed per parent. Daughter diagnostics apply only to complete charged chains. `PadLayers` counts distinct layers with any contributed electrons. `OwnedLayers` counts layers with a winning cluster vote. For a missing fit, `noPads`, `short` and `fewOwned` flag missing signal or insufficient layers at the pad or ownership stage. `mixed` means at least one owned cluster entered a track but no track voted for the daughter. `unused` means no owned cluster entered a track. `unfitted` indicates an owned track with no successful fit. `MinAbsDpOverP` is the smallest absolute fractional momentum error among fits passing charge and PID.

### Compare secondary Hough for Ξ reconstruction

From `build/`, track the same electron-mode Ξ sample twice. Keep the hybrid primary search in both runs. Skip the second command if you already have the corresponding default `xi_tracked.root`.

```sh
Analyzer/bin/TPCTrack Out/xi.root -o xi_hough_off.root --set TRACKING.Source=smeared --set TRACKING.SecondarySearch=false
Analyzer/bin/TPCTrack Out/xi.root --set TRACKING.Source=smeared
root -l -b -q 'Analyzer/exe/src/CompareXiHough.C("Analyzer/out/TPCTrack/xi_hough_off.root","Analyzer/out/TPCTrack/xi_tracked.root",1.0)'
```

Pass the off file first, then the on file and the axial field in tesla. The macro checks tracking settings, generated tracks and primary fits. It reruns the same Ξ selection on both inputs. Only the second input can have appended free-circle Hough tracks (`patternflag=2`).

The output prefix is `figs/<on-file-stem>_xi_hough`.

- The PNG compares efficiencies and shows Λ proton and antiproton fit efficiency versus generated |d₀| with 68% Wilson intervals.
- The CSV counts unique parents, pair events and fitted daughters gained or lost. Charged chains require all three charged daughters. Sampled rows require electron contributions on at least `minClusters` distinct pad layers per relevant daughter. Pair combinations in the last two rows can include multiple candidates per event.
- The `_events.csv` file lists entries where either parent changed selection stage. Filter for `pairOff=0` and `pairOn=1` to inspect recovered pairs. The last two columns list daughter roles filled by secondary tracks across all matched candidates in the Ξ mass window. Use the entry number in the event display.

### Cascade event display

From `build/`, open the saved reconstruction or export one zero-based tracking entry.

```sh
root -l 'Analyzer/exe/src/DisplayXi.C("Out/xi_candidates.root",0)'
root -l -b -q 'Analyzer/exe/src/DisplayXi.C("Out/xi_candidates.root",29,"figs/xi_29.png")'
```

`DisplayXi` reads the TPCTrack file named in the reconstruction and also checks beside the reconstruction file. If you renamed the tracked file, supply its path as argument four. The display joins candidates by event ID and reads the saved helices. Generated information requires Geant4 truth in the tracked file.

- **Event** steps through all entries, including misses. **Pair >** skips to the next event containing a reconstructed pair.
- **Group** cycles through available pairs, individual cascades and V0 (Λ or anti-Λ) hypotheses. **Cand** steps through that group in file order. The sidebar gives zero-based candidate indices.
- Click either XY map to recenter the zoom. Use **+**, **−** and **Focus** to resize or restore it. **Gen** and **Reco** toggle the overlays independently.

Blue marks the Ξ⁻ chain and orange the anti-Ξ⁺ chain. Circles mark Ξ decays and squares mark Λ decays. Open symbols use the daughter production positions recorded by Geant4. Filled symbols show reconstructed vertices. Dotted curves extend fitted daughter helices toward the decay vertices.

**Gen PID** lists true daughters by role and Geant4 ID (G). **Reco PID** gives the selected mass hypothesis and tracking index (T). A question mark means both hypotheses were allowed. **dE/dx** shows the measured loss in keV/cm. **Owner** shows the cluster-vote winner for that track. Pink highlights a different Geant4 ID, even for two pions with identical charge. The primary vertex comes from the generator. Missing values appear as dashes.

## TPC performance

Use a completed `TPCTrack` file reconstructed from smeared electron-mode pads. Tracking embeds the [electron owners and production tracks](../README.md#geant4-truth-in-electron-mode) needed for both voting methods. The estimator reads the saved cluster and electron votes directly. It accepts only a tracked file with embedded truth. If an older file lacks these branches, rerun `TPCTrack` to create a new tracked file.

```sh
Analyzer/bin/TPCPerformance Analyzer/out/TPCTrack/pions_tracked.root --mode elementary
Analyzer/bin/TPCPerformance Analyzer/out/TPCTrack/mixed_ions_tracked.root --mode ion
Analyzer/bin/TPCPerformance Analyzer/out/TPCTrack/pions_tracked.root --set PERFORMANCE.Policy=electron -o comparison.root
```

Choose `cluster` or `electron` voting with `PERFORMANCE.Policy`. Set `FIELD.Bz` to the transport field in tesla. The estimator writes results under `Analyzer/out/TPCPerformance/` and [generator distributions](#generator-distributions), resolution, efficiency, fit quality and energy loss plots under its `figs/` directory. Choose a fresh output name for each run.

See [Helix and GenFit performance](#helix-and-genfit-performance)
for the matching criteria, track purity and p-value distributions.

### Performance modes

Select `--mode elementary` or `--mode ion`, or set `Mode` in `Analyzer/param/performance.param`. Both modes use all eligible primaries in the inclusive plots. Changing the plot mode leaves tracking, PID and ownership unchanged.

- **Elementary** is the default. The dE/dx plot uses total momentum and shows pion, kaon and proton reference curves. The output is `<input>_<policy>_performance.root`.
- **Ion** adds light-ion reference curves, switches the dE/dx axes to rigidity and writes `<input>_<policy>_ion_performance.root`. The summary `*_species.png` compares π⁻, π⁺, p, d, t, ³He, ⁴He, ⁶Li and ⁷Li by generated PDG code. Each denominator includes missed primaries of that species. The momentum width uses all matches, including helix fallbacks and wrong charge assignments. A point requires ten matches.

For each species present, open `*_<species>_efficiency.png` and `*_<species>_resolution.png`. GenFit samples also produce `*_<species>_resolution_genfit.png`. The same ROOT keys as in the inclusive plots appear under `species/<species>/`. The directory names are `PiMinus`, `PiPlus`, `Proton`, `Deuteron`, `Triton`, `He3`, `He4`, `Li6` and `Li7`. For example, `species/He4/efficiency2D` gives ⁴He efficiency versus generated momentum and cos θ. The file also stores `performanceMode`, `speciesCanvas`, `efficiencyVsSpecies` and `resolutionVsSpecies` in ion mode.

### Ownership and efficiency

1. Sum electrons from every member pad by depositing Geant4 track ID. The ID with the most electrons owns the cluster. Daughters keep their own IDs.
2. In **cluster voting** each uniquely owned cluster casts one vote. In **electron voting** all electrons on all member pads vote directly, including minority contributions and tied clusters. A tie for first leaves that cluster or track unassigned (−1). No minimum purity cut is applied.
3. Count a generated primary once if a successful fit votes for it. For split tracks, prefer the largest winning vote count, then higher vote fraction, then lower reconstructed index. Momentum agreement plays no role in the selection.

Efficiency divides matched primaries by **all generated charged primaries with nonzero momentum**, including those outside acceptance and events with no hits. Plots show efficiency versus production momentum and cos θ, their 2D map, and fitted versus generated momentum. Blank map bins have no generated particles. One-dimensional error bars are 68% Wilson intervals.

### Per-track cluster quality

Both performance trees store `patternflag` (0 for following, 1 for beam-axis Hough, 2 for secondary Hough) and `trackPurity` (the original cluster-vote purity). The `tracks` tree records each candidate. The `primaries` tree uses the best matched candidate, with −1 and NaN for misses. Older files use `trackMethod` and saved cluster votes to recover these values. A missing or unknown finder gives −1.

Each reconstructed track has a Geant4 owner from voting, including when the owner is a secondary particle. Let M be the number of clusters on the track owned by that particle. The tracked tree uses cluster voting. The performance trees use the requested voting policy to choose the particle, then count clusters under the same definitions.

| Tracked tree | Performance trees | Meaning |
|---|---|---|
| `trackNMatchedClusters` | `nMatchedClusters` | M |
| `trackNTruthClusters` | `nTruthClusters` | All clusters owned by that particle in this event |
| `trackClusterPurity` | `clusterPurity` | M divided by all clusters on the reconstructed track, including ties and contamination |
| `trackClusterEfficiency` | `clusterEfficiency` | M divided by all clusters owned by that particle, including unassigned clusters and those on other tracks |

Both ratios are fractions. An unresolved track owner gives NaN for both. An electron-vote winner can own zero clusters, giving zero purity and undefined efficiency. A split track can be pure and still have low efficiency. For example, a fragment with 8 correctly assigned clusters out of 10 and 16 available has purity 0.8 and efficiency 0.5.

### Single-cluster position resolution

Run the following from `build/` on a tracked file. The optional second file enables a paired comparison with the same events after `RefitTPC`.

```sh
root -l -b -q 'Analyzer/exe/src/TPCPositionResolution.C("Analyzer/out/TPCTrack/mixed_secondary.root","Out/mixed_refit.root")'
```

The remaining arguments are the sampling stride (25), readout Z in mm (−600) and maximum events (0 for all). The fixed random seed selects each original cluster with probability 1/stride on fitted tracks of at least six clusters. Use stride 1 for every point. All newly assigned clusters are studied separately. The paired comparison drops a point from both stages if either leave-one-out fit fails.

The transverse residual is the signed distance to the fitted circle. The Z residual uses the helix at the measured XY projection on the corresponding turn. Each selected cluster is omitted in turn and the seed and χ² fit are rebuilt. Following the [geometric mean approach](https://agenda.linearcollider.org/event/1326/contributions/2452/attachments/1725/2862/RDiener_TPC-Jamboree_2007.pdf#page=23), the estimate is √(w_in × w_out). Here each width is half the 16th-to-84th percentile range. Track selection, angle, scattering and extrapolation affect this estimate. The two widths describe effective tracking precision and cannot directly set the intrinsic X, Y and Z covariance.

The macro refreshes `figs/<tracked-stem>_position.{root,csv,png}`. The ROOT tree retains signed residuals and cluster indices. The CSV includes drift and polar-angle bins for the original tracks. Statistical errors use the scatter of 20 disjoint event groups divided by √20 and are omitted for sparse bins. Run `root -l -b -q 'Analyzer/tests/PositionResolutionTest.C()'` to test the estimator.

#### Layer geometry and diffusion

The additional `_position_geometry.png` and `_position_geometry.csv` files compare original clusters at similar angles and drift distances. The `joint` rows use 10° × 10° × 100 mm bins with at least 50 entries. The figure shows one variable at a time within the cuts printed above each panel. The CSV gives mean angles, mean drift and mean pad-hit count for each bin.

The helix fitted without the cluster determines two unsigned angles at the transverse projection. Incidence α is the angle between the XY tangent and the local radial layer normal. Dip λ is the angle above or below the XY plane. Inward and outward crossings share the same angle convention. For nominal layer depth h = 10.5 mm, the local straight-line spans are h tan α along the layer and h tan λ / cos α along Z. The ROOT branches `spanPhiMM` and `spanZMM` are geometric estimates. They are unreliable near a turning point and undefined at tangency.

The last two optional macro arguments are the transverse and longitudinal diffusion coefficients in mm/√cm (defaults 0.120 and 0.300). The single-electron RMS is D √(driftMM / 10), per transverse coordinate or along Z. Use the coefficients and readout position from your simulation. They provide a reference curve only. The measured cluster widths include pad sampling, charge sharing, track angle and fit effects.

To check diffusion independently in electron mode, run `root -l -b -q 'Analyzer/exe/src/CheckTPCDiffusion.C("Out/mixed.root")'` on the **simulation** file. This optional check matches each cloud centroid to its raw step and weights its squared displacement by the generated electron count to recover the single-electron variance. The comparison with the stored diffusion settings goes to `figs/mixed_diffusion.csv`. The position estimator itself uses only tracked files.

### Momentum resolution

For each match, compute `pHelix = 0.000299792458 × |q Bz| × helix_r / cos(helix_dz)` in GeV/c using charge in e, radius in mm and pitch in radians. Compare the selected `pFit` (corrected when available) with production momentum. The residual is `(pFit − pGen) / pGen`. Report its median bias and central 68% half-width `(P84 − P16) / 2`. This limits the influence of extreme fitted radii. All matches enter the statistics, including overflow in the momentum response plot.

Resolution points use mean measured 3D length, cluster count, generated momentum or generated cos θ within each bin. Horizontal bars span the bin. Vertical bars show the central 68% of 300 bootstrap estimates. Bins with fewer than ten matches have no point. Wide ranges use a logarithmic vertical axis.

### Fit quality and momentum comparison

The tracked tree stores two signed pulls per assigned cluster in `clusterPullXY` and `clusterPullZ`. These are inclusive residuals from the fitted track divided by the final uncertainties, including the common scale. For the adaptive fit, positive XY means outside the circle and positive Z means above the helix at the transverse projection. The constant 3D fit projects onto the outward radial and upward normal directions at the closest point. Use `clusterTrack` to identify the fit. The two squared pulls sum to `clusterChi2`. Unassigned clusters and failed fits have NaN diagnostics.

The sum over a track gives `trackChi2`. The branches `trackNdf`, `trackChi2Ndf` and `trackPValue` give the degrees of freedom, reduced χ² and upper-tail probability `TMath::Prob(trackChi2, trackNdf)`. These quantities also appear in both performance trees. The probability assumes independent Gaussian errors with the stated widths. Correlations, material effects and outliers can affect its calibration. The pulls use clusters that participated in fitting, so the fit itself can narrow the distributions.

The fit-quality plot includes every successful fit. The p-value comparison uses one selected match per primary and the same four axes and width estimator as the inclusive momentum plot. It compares strictly above and strictly below 0.01. Equal or missing values enter neither group. No cut changes the efficiency calculation. Older files with χ² and ndf support the comparison directly. Rerun tracking to populate missing cluster pulls.

### Specific energy loss

Elementary mode plots measured dE/dx against fitted and generated momentum. Ion mode uses rigidity `R = p/|q|`, with charge in units of e. The fitted panel uses `pFit/fitAbsCharge` from the active reconstruction. The custom P20 filter and older files without charge information assume unit charge. The generated panel uses `pGen/|charge|`. Both panels use the same selected matches. The fitted axis extends to 1.2 times the generated rigidity limit. Higher values remain in the ROOT overflow bins.

Mixed pion and proton samples have separate panels for these species. Ion mode also produces `figs/<stem>_dedx_ions.png` with one panel each for d, t, ³He, ⁴He, ⁶Li and ⁷Li. Generated PDG codes group the tracks. All six panels share the same color scale for tracks per bin.

Each calibrated curve multiplies the unit-charge P20 Bethe–Bloch mean at momentum |Z|R by Z² and by a species-dependent response at rigidity R. The mean uses a lower limit of 0.1 on p/m. The pion curve covers both signs. The kaon line is an uncalibrated reference only. Physical energy loss in transport remains unchanged. PID evaluates the curves at the initial helix rigidity. The plots retain the fitted and generated momentum axes, so backward energy corrections can shift low-momentum bands relative to these curves.

The `primaries.dEdx` branch copies `trackdEdx` from the selected reconstructed track in eV/mm and is NaN for misses. The plots multiply that value by 0.01 to obtain keV/cm and use logarithmically spaced bins.

The tracker estimates the path through each sensitive pad layer as `Lᵢ = padLength / |cos(αᵢ) cos(λ)|`. The incidence angle αᵢ uses the local helix tangent and radial layer normal. λ is the dip angle. This approximation uses the 10 mm active thickness for full pad sampling (`PadConfig 1`), excludes gaps and becomes less accurate near a turning point or a partial crossing. A cluster spanning two sectors counts once. Clusters with no usable projection or no positive finite deposited energy are skipped.

Sort the N usable clusters by increasing `Eᵢ/Lᵢ`. Keep the first `max(1, floor(0.8 N))` and calculate `trackdEdx = Σ Eᵢ / Σ Lᵢ` over that same subset. A track without usable samples returns zero. The seed, fitted track and refitted track each use their own helix. No truth or TOF measurements enter this calculation.

The calibration uses the even event IDs from `mixed_tracked.root` and `ions_tracked.root` with the `dEdx=truncated80LayerPath` estimator. Select one fitted track per primary by cluster voting, then require at least 20 clusters and 95% cluster purity. MC identities group the training examples. Each bin stores the median ratio of measured to predicted loss at the median **helix** rigidity. Use bins 0.05 GeV/c wide below 0.3 GeV/c and 0.1 GeV/c above, keeping bins with at least 75 examples. Interpolate linearly between response values and hold each endpoint factor constant beyond its calibrated range. The extrapolated tails are less reliable. Reserve odd event IDs for validation.

To reproduce the table, run the following commands from `Analyzer/`. The macro reads the two tracked files and writes a separate table for review.

```sh
root -l -b -q 'exe/src/CalibrateDEdx.C()'
diff -u include/TPCDEdxBands.inc TPCDEdxBands.inc
```

After adopting a new table in `include/TPCDEdxBands.inc`, rebuild with `cmake --build build -j`. The nominal `TRACKING.DEdxScale=0.58` uses the calibrated curves directly. Other values multiply all predictions by `DEdxScale / 0.58`. The measured `trackdEdx` stays unchanged.

### Combined PID

`TPCPerformance` recomputes two automatic pre-fit decisions from the tracked file. The `tracks` and `primaries` trees store `pidDEdxPdg` and `pidCombinedPdg` as signed PDG codes. Zero means unavailable. Combined PID requires both dE/dx and TOF. The study uses `GenfitIons` to choose the hypothesis set and compares both estimators even when timing was disabled during tracking. The `*_pid_combined.png` matrices compare the same matched tracks, normalized by generated species. `pidDEdxMatched` and `pidCombinedMatched` store counts and `pidCombinedFailed` counts missing decisions by species. These plots include all events. For an independent comparison on the calibration samples select `eventID%2==1 && pidCombinedPdg!=0`.

Running `TPCPerformance` preserves the original GenFit assignments. The `*_ion_pid.png` panel describes those stored fits. Run `TPCTrack` with a fresh output name to apply the new criteria during fitting. The `tracking` metadata records the PID calibration, timing switch and resolution.

#### PID score plots

Use `bin/TPCPerformance out/TPCTrack/ions_tracked.root --mode ion -o ions_scores.root` from `Analyzer/`. Look in `out/TPCPerformance/figs/` for these figures.

| Filename suffix | What to read |
|---|---|
| `_pid_scores.png` | For each generated species, compare the true hypothesis with the lowest-scoring alternative on each track. |
| `_pid_score_{combined,tof,dedx}.png` | Each panel fixes the generated species. The horizontal axis lists the hypotheses tested before fitting. The blue point marks the true species. |
| `_pid_score_{combined,tof,dedx}_pq.png` | Each curve shows one hypothesis versus signed helix p/q, using medians in 0.05 GeV/c bins with at least 20 tracks. |

Lower scores are preferred. The vertical axis is logarithmic. Points on the species plots show medians and bars span the 16th to 84th percentiles. All three scores use the same TOF-matched tracks. The combined score is the track-by-track sum of the dE/dx and timing penalties, before adding any GenFit fit-quality term. Its median can differ from the sum of the two medians.

The ROOT tree `pidScoresByTrack` has one entry per selected primary with both measurements. Use the same index into `hypothesisPdg`, `scoreDEdx`, `scoreTOF` and `scoreCombined`. The branch `pOverQ` uses the initial helix rigidity and measured charge sign. The figures group tracks by generated `pdg` and require that species to be among the tested hypotheses. Tracks with a charge-sign mismatch remain in the tree. The ROOT parameter `pidScorePlotted` counts the tracks in the species plots.

### Proton–pion PID separation

Use a mixed sample to measure how well dE/dx distinguishes protons from charged pions. The figure `figs/<stem>_pid_separation.png` uses one selected match per generated primary. The generated PDG code labels the species (2212 or ±211). The measurement uses each track's reconstructed dE/dx and either fitted momentum (elementary) or fitted rigidity `pFit/fitAbsCharge` (ion).

The upper left panel shows the median dE/dx and the 16th to 84th percentiles for each species. The upper right panel shows the distance between band centers divided by their average width in each bin.

| ROOT graph | Center | Width |
|---|---|---|
| `pidSeparationVsPFit` | Mean | Sample standard deviation |
| `pidSeparation68VsPFit` | Median | Half the 16th to 84th percentile range |

Both use `S = 2 |center_p − center_π| / (width_p + width_π)`. Larger values mean better separation. Long tails affect the mean and standard deviation more strongly. Neither curve directly measures the probability of a PID mistake.

The 24 equal bins span the fitted horizontal range of the dE/dx plot. Each band requires at least ten finite, positive dE/dx measurements per bin. Separation requires both bands and a positive average width. Horizontal bars on the right span the bin. Vertical bars show the central 68% of 300 bootstrap estimates, resampling each species separately.

The performance ROOT file also stores `pidSeparationCanvas`, the two band graphs `pidMedianPion` and `pidMedianProton`, and the histograms `pidCountsPion` and `pidCountsProton`, including overflow.

#### Proton efficiency and pion misidentification

The lower panels evaluate the two-species dE/dx rule using **helix rigidity before energy-loss correction**. This avoids feeding the mass-dependent refit back into PID. The rule compares the measured loss to the calibrated P20 expectation for each mass. The score is the absolute log-distance for the pion minus that for the proton. Positive scores select protons. The study evaluates this rule even for files reconstructed with a fixed mass.

- The lower left shows the fraction selected as protons among matched protons (`pidProtonEfficiency`) and among matched charged pions (`pidPionMisID`). Both ROOT objects are `TEfficiency` fractions. The plot shows percentages with 68% Wilson intervals for bins with at least ten valid tracks of that species.
- The lower right scans the score threshold. The `pidROC` graph gives proton efficiency versus pion misidentification in percent. Equal scores enter together. The marker `pidDefaultPoint` uses the strict threshold of zero. The scan includes momentum overflow and requires ten valid matches per species overall.

These rates exclude unmatched primaries and invalid measurements. They describe PID conditional on reconstruction. Generated species labels only determine the denominators.

### Time-of-flight separation

Run from `Analyzer/` with a fresh output name. The default Gaussian timing resolution is **300 ps** per hit. Set `TOFSigmaPs` in `param/performance.param` or override it on the command line. Zero disables smearing.

```sh
bin/TPCPerformance out/TPCTrack/mixed_tracked.root -o mixed_tof.root
bin/TPCPerformance out/TPCTrack/ions_tracked.root --mode ion --set PERFORMANCE.TOFSigmaPs=300 -o ions_tof.root
```

Open `out/TPCPerformance/figs/<stem>_tof_separation.png`. The first panel shows mass squared versus signed fitted p/q, with q in units of e. The second shows β in elementary mode and m²/q² in ion mode. The latter allows comparison without assuming a charge magnitude.

The analyzer extrapolates each fitted helix past its last cluster to the BTOF hit radius or FTOF hit z plane. It assigns the closest track–hit pairs within 45 mm in 3D, using each track and hit once. The path L starts at the helix's closest approach to the beam axis. The time t is the energy-weighted hit time plus a reproducible Gaussian fluctuation, assuming t₀ = 0. This start point is approximate for displaced tracks. Matching uses neither MC hit ownership nor simulated flight length.

With β = L/(ct), the analyzer calculates m² = pFit²(1/β² − 1). The curvature and field give the charge sign. The tracking charge hypothesis gives |q|, defaulting to one when unavailable. Negative m² from timing fluctuations is retained.

The `tracks` and `primaries` trees store `tofStatus`, `tofHitIndex`, `tofDetector` (0 barrel, 1 forward), `tofSegment`, `tofResidual` and `tofPath` in mm, `tofTime` in ns, `tofBeta`, `tofPOverQ`, `tofMass2` and `tofMass2OverQ2`. A missing or unusable measurement gives `tofStatus=0` and NaN mass values. There is no dE/dx fallback.

The match efficiency counts one selected TPC track per reconstructed primary. Failures stay in its denominator. Only valid matches enter the mass plots and separation power. The latter compares the medians of m²/q² divided by the average σ₆₈ in each 0.1 GeV/c bin of p/|q|. Each species needs at least ten matches per bin. MC labels group the species for this comparison. The same hit matching and time smearing are available to GenFit at reconstruction time.

### Generator distributions

`TPCPerformance` saves `Analyzer/out/TPCPerformance/figs/<stem>_generator.png` and
the ROOT canvas `generatorCanvas`. The header shows the generator mode and
seed when available. The plots count every generated primary, including
neutral particles and tracks missed by reconstruction. The efficiency
denominator still uses charged primaries with nonzero momentum.

The numeric distributions use unfilled ROOT histograms with entries, mean
and standard deviation. The species plot labels each bin with its count.
Performance and cluster charge maps use ROOT's default palette for `COLZ`.
Set `Palette` in [visual.param](param/visual.param) to a ROOT palette name
or ID, such as `kRainBow` or `55`. Use `--set VISUAL.Palette=kViridis` for
one run. Explicit palette selections persist when you reopen a saved canvas.

Read `eventID` and `genN` from the performance file's `ownership` tree for
individual events. The histograms are `generatorNTracks`, `generatorPID`,
`generatorP` (GeV/c), `generatorTheta`, `generatorCosTheta` and
`generatorPhi`. Angles are in degrees, measured from +z for polar angle
and from +x toward +y for azimuth. Primaries at rest have no direction.
Tracks parallel to z have no azimuth.

### Helix and GenFit performance

From `build/`, run `Analyzer/bin/TPCPerformance Analyzer/out/TPCTrack/mixed_tracked.root -o mixed_comparison.root`
with a fresh output name. Find the figures in `Analyzer/out/TPCPerformance/figs/`.

- `*_resolution.png` overlays helix (blue circles) and GenFit (orange triangles)
  for the same matched charged primaries with both fits available. Each
  panel shows the central 68% half-width of `(p - pGen) / pGen` versus measured
  length, cluster count, generated momentum or generated cos θ. Each point
  requires at least ten pairs. If no bin qualifies or the file lacks GenFit
  results, the plot shows the inclusive `pFit` resolution.
- `*_resolution_genfit.png` repeats the paired comparison and adds track
  purity and the two fit probabilities. The probability overlay requires
  both p-values to be available.
- `*_fit_quality.png` includes all reconstructed candidates, including
  secondary and split tracks. Each histogram uses its available values.
  Purity is the fraction of assigned clusters owned by the cluster-vote
  winner. Tracks with no winner have undefined purity.

With GenFit results, ion mode adds `*_ion_pid.png` with measured dE/dx against helix rigidity and a count matrix of generated versus selected species. Each matched primary contributes once. Other includes hypotheses outside the nine generated species. Fail counts unsuccessful corrections. The performance trees record `rigidity`, `genfitPdg` and `genfitCharge`. Both the helix baseline and its fallback use the reconstructed |Z|, with unit charge for older files lacking this branch.

The performance trees retain `pHelix`, `pGenfit`, `trackPurity`,
`trackPValue` (helix) and `genfitPValue` (computed from GenFit χ² and ndf).
Failed GenFit fits leave `pGenfit` and `genfitPValue` undefined. The standard
`pFit` still uses the configured correction with helix fallback. The ROOT
file keeps the inclusive `resolutionVs*` graphs without a suffix, even when
`resolutionCanvas` displays the paired curves. The extended comparison is
stored as `genfitResolutionCanvas` and the paired fractional widths as
`resolution68PairedHelix` and `resolution68PairedGenfit`.

### Performance ROOT objects

- `fitQualityCanvas` shows `clusterPullXY`, `clusterPullZ`, `trackChi2`, `trackChi2Ndf` and `trackPValue` histograms.
- `pValueResolutionCanvas` compares the groups. Read `resolution68PValueAbove` and `resolution68PValueBelow` as fractions. Counts are `matchesPValueAbove`, `matchesPValueBelow` and `matchesPValueExcluded`. The binned graphs and count histograms use the suffixes `PValueAbove` and `PValueBelow`.
- `efficiencyCanvas`, `resolutionCanvas` and `dEdxCanvas` store the inclusive views. The dE/dx histograms are `dEdxVsPFit`, `dEdxVsPGen`, `dEdxVsPFitPion` and `dEdxVsPFitProton`.
- `dEdxBetheBlochPion`, `dEdxBetheBlochKaon` and `dEdxBetheBlochProton` store the reference curves as ROOT graphs in GeV/c and keV/cm.
- In ion mode, `ionDedxCanvas` stores the six panels. Append `Deuteron`, `Triton`, `He3`, `He4`, `Li6` or `Li7` to `dEdxVsPFit` for each histogram and to `dEdxBetheBloch` for its reference curve.
- `ownership` follows tracked entry order. The prefixes `clusterOwner`, `trackClusterOwner` and `trackElectronOwner` have suffixes `ID`, `Votes` and `Total` for the winner, highest tally and all votes cast. Use the original cluster or reconstructed track index.
- `tracks` holds every reconstructed candidate, including secondaries, split fragments, unresolved owners and failed fits. Use `eventID` and `recoIndex` to join with tracking. The direct owner is `trackID`, the immediate parent is `parentID`, and the original primary is `primaryID`. Select `parentID > 0 && fitted` for fitted secondaries. A tied owner has `trackID=-1`. The particle momentum is evaluated at its own production vertex.
- `primaries` holds one row per eligible primary. Use `eventID` and `trackID` for identity. `recoIndex=-1` denotes a miss, with NaN fitted quantities. The tree also records `nCandidates`, `pdg`, `charge`, `pGen`, `cosTheta`, `pFit`, `deltaPOverP`, `length` and `nClusters`.
- `efficiency`, `efficiencyVsP`, `efficiencyVsCosTheta` and `efficiency2D` retain passed and total histograms. `resolution68` and `medianBias` are fractions. `resolutionVs*` graphs use percent and `matchesVs*` histograms give bin counts.

## Inspect pad clustering

From `build/`, use the first command for the full event or the second to open diagnostics for a specific cluster.

```sh
root ./Analyzer/exe/src/DisplayClusters.C
root -l 'Analyzer/exe/src/DisplayClusters.C("Out/pions.root",0,178,15.,true,"auto")'
```

Arguments are input file, zero-based entry, cluster index (−1 opens the monitor), maximum pairwise Z gap in mm, cross-sector flag, pad source and optional PNG path. The PNG captures the requested view. The default input is `Out/pions.root`. On Geant4 input, `auto` prefers smeared pad hits. Tracked input uses the stored pad samples and reclusters with the supplied settings.

### Find a cluster

- Browse events with **Event**. Click anywhere in global XY to center the dashed 100 × 100 mm window there. **Local XY** always shows the pad boundaries. Gray dots mark raw hits, blue circles mark pad hits and green diamonds mark clusters. All three appear by default. **Overlay** cycles through pad hits, raw hits, clusters alone and both overlays. With smeared Geant4 input, raw points represent electron cloud centroids. Tracked files with embedded overlays show the original Geant4 step positions, as in the tracking display.
- Use **< Track** and **Track >** to move between tracks in the same event. The zoom centers halfway along the transverse path. Lavender points show the selected track. Click along it in global XY to move the window while keeping the highlight. The highlight clears when the window no longer contains that track.
- On Geant4 input, **MC** identifies a primary track with raw hits in the selected source. If no primary is available, the viewer cycles through all recorded raw track IDs. On tracked input, **Reco** identifies a saved track by its zero-based index. Its positions come from the original reconstruction and stay fixed during trial cut changes.
- Pink regions in the global plots and red squares in Local XY flag at least two distinct clusters for one track on one layer, including across sectors. The default list groups these clusters by track and layer, starting with the largest count. Each row opens one cluster. A track can cross a layer more than once, so inspect the hits before interpreting a flag as a clustering error.
- **Change list** cycles between repeated clusters, widest Z spans and smallest Z gaps. Span is the difference between the highest and lowest member Z. Gap is the smallest absolute Z difference between hits in different clusters on the same or adjacent pads of one layer. It includes sector neighbors even when joining sectors is disabled. A dash means no such neighbor.
- Click a cluster in **Local XY** to open its diagnostics without moving the window. **Inspect Z** opens the highlighted cluster, initially the one nearest the zoom center. Select from the radius-versus-Z projection or ranked list to recenter on that cluster. **Global** brings the monitor back to the front.

### Pad charge sharing

Click **Charge** in either the event monitor or the cluster inspector. The color map counts one entry per physical pad in each **proton-owned cluster with at least two pads and an energy-weighted centroid at z > 0**. With the default readout plane at −600 mm, this selects drift distances above 600 mm. All pads in a qualifying cluster contribute, even if a member lies at z ≤ 0. The red line shows the mean fraction in each horizontal bin. Open circles identify the selected cluster when it passes all cuts.

The display repeats the electron vote after each trial clustering. It requires a unique winning Geant4 track with PDG code 2212, including secondary protons. The vote selects the whole cluster and preserves its measured charge and centroid. Without electron votes, all linked raw hits must identify the same proton. Older files with only generator IDs can identify only primary protons. Missing or ambiguous ownership never counts as a proton.

- The horizontal offset is the cluster center minus the pad center in mm, projected onto the pad sector's local X axis. Positive values point toward increasing pad rows. Each pad uses its own sector even when a cluster crosses a boundary.
- The vertical fraction is the pad's electron count divided by the total count in that cluster. The display combines multiple Z samples from the same pad first. If any member lacks a positive count, it uses deposited energy for the whole cluster. Only clusters with at least two distinct pads enter the map, mean profile and selection overlay. Single-pad clusters remain available in the event and inspector views.

The distribution covers the block of 100 entries containing the current event (0–99, 100–199 and so on). The last block can be shorter. Changing the Z cut or sector setting recomputes the distribution. The visible range is about ±15 mm. Pads outside this range still contribute to the cluster total.

### Charge sharing by drift length

From **Charge**, click **Drift intervals** or run `pad_view::Drift()` in ROOT. The six panels cover the full chamber, including z ≤ 0, with the same proton and multi-pad selection. Drift length is the absolute distance from the cluster centroid to the readout plane along Z. Each 200 mm interval includes its lower edge. The last interval also includes 1,200 mm.

The scan uses the block of 1,000 entries containing the current event, shortened at the end of the file. It randomly samples whole clusters without replacement (seed 41723), matching each populated interval to the smallest nonempty count. Empty intervals stay blank. All panels share a logarithmic color scale. Pad counts can differ because each cluster retains all its pads.

To save the views and interval statistics from `Analyzer/`, run

```sh
bin/ClusterDisplay out/TPCTrack/mixed_tracked.root --batch -o mixed_protons.png
```

Under `out/ClusterDisplay/`, this writes `mixed_protons.png`, `mixed_protons_charge.png`, `mixed_protons_drift.png` and `mixed_protons_drift.csv`. The CSV reports counts before and after sampling, the mean largest pad fraction per cluster and the mean fraction for pads with offsets in [−0.25, 0.25) mm. The ROOT macro uses the same suffixes when given an output path.

### How the monitor counts clusters

**MC ID** uses all contributing Geant4 tracks. Electron mode follows the recorded contributor indices. Other modes group raw hits by pad, sort by Z and use each pad hit's stored raw count. A cluster shared by two tracks counts once for each. The monitor recalculates the groups after each trial cut.

On tracked input the monitor reads the stored raw coordinates and uses the electron owner IDs for each pad when available. For older files it can also read overlays from a verified Geant4 event. Without MC links, **Reco ID** uses saved pad-to-track assignments and excludes unassigned pads. The legend reports missing raw hits or missing track links.

### Diagnose a selection

**Inspect Z** in the tracking window opens diagnostics for the cluster nearest the zoom center with the tracking settings. The diagnostic footer identifies the hit pair defining the gap. The two rows are shaded in the table. **Neighbor** switches to the other cluster.

- Click a cluster in **Event XY**. **Local pads** shows the pad polygons and other layers in gray. Teal marks members, orange marks other hits on the selected layer and purple marks the energy-weighted centroid.
- **Z separation** uses the lowest member Z as a plotting reference. Teal lines show the links used to join the group. The purple dashed line marks its energy-weighted mean. **Min gap** gives the smallest absolute Z difference to another member on the same or an adjacent pad, respecting the sector setting. A dash means there is no eligible member.
- The neighborhood extends six pad columns beyond each side of the cluster, including across sector boundaries. Triangles flag hits beyond the detail range. Choose **Z range** to include them. Click a point in the Z plot to distinguish multiple hits on one pad.
- Use **±1 mm**, **±5 mm** or **Sectors** to re-run clustering for this entry. The inspector follows the anchor hit when a cluster splits or merges. Cluster IDs can change. At the ROOT prompt, `pad_view::SetSpan(2.5)` sets a precise cut.
- **Pair cut** compares eight cuts without altering the selection. **Anchor group** counts hits in the cluster containing the anchor. **Event clusters** counts all clusters in this event. Inspect the affected hits at each jump and check tracking accuracy separately.

For example, hits on three consecutive pads at Z = 0, 12 and 22 mm form one cluster with a 15 mm cut. The two gaps are 12 and 10 mm. A 10 mm cut leaves the first hit separate and joins the other two.

The controls leave files and running fits unchanged. For a different pair cut, run `Analyzer/bin/TPCTrack Out/pions.root -o pions_8mm.root --set TRACKING.MaxZSpan=8`.

## Interactive track display

Use `DisplayTPC.C` to browse completed tracking results with the same viewer as `Analyzer/bin/TPCTrack`. It reads the saved fits without running pattern recognition or rewriting the file. From `build/`, open an interactive session or save one event in batch mode.

```bash
root -l 'Analyzer/exe/src/DisplayTPC.C("Analyzer/out/TPCTrack/pions_tracked.root",0,0)'
mkdir -p figs
root -l -b -q 'Analyzer/exe/src/DisplayTPC.C("Analyzer/out/TPCTrack/pions_tracked.root",0,0,"figs/track.png")'
```

The first argument is the tracked file. Optional arguments select the zero-based entry and reconstructed track index (both default to 0), followed by an image path. Omit `-b -q` for the interactive controls. Use **Inspect Z** to open pad diagnostics near the zoom center.

New tracking files carry `TPCrawX/Y/Z` and the TOF detector, segment, track ID, position, time and energy vectors. The viewer can read all overlays from the tracked file alone. For older tracking files without these overlays, the viewer checks for a matching simulation at the original location or beside the tracked file. You can supply a relocated simulation as the fifth argument. Without a match, the saved pads, clusters and helices remain available.

Click either map to center the 100 mm square and inspect a pad. A click selects the track with the largest assigned pad deposit there, or a nearby cluster's track. The green band marks the selected layer in that sector and amber marks the pad. Use the header buttons to switch events or tracks and toggle overlays. The side plot shows Z versus transverse arc length for the selected track.

The **TOF** button toggles the barrel and forward overlays. Blue squares mark BTOF hits and green triangles mark FTOF hits. The projected forward bars use 50% opacity. Click a hit to center the zoom and inspect the segment, time, energy, position and Geant4 track ID. The reconstructed track selection stays unchanged. The displayed TOF track ID is a Geant4 ID and has no reconstruction association. Older files without the TOF vectors still show the detector outlines.

- **Stored fit** shows the saved helix and χ² / ndf when `trackFitted` is set.
- **Display fit** is a preview for older files without `trackNdf`. It uses geometric least squares for the XY circle and a line in Z versus unwrapped transverse arc length.
- **Seed** uses a dashed curve if fitting fails. Energy and dE/dx always come from the tracking file.

### Filter events by track ownership

From `build/`, pass a condition as the second argument. The optional third argument is the first zero-based entry to search. The fourth is an image path for the first match.

```bash
root -l 'Analyzer/exe/src/DisplayTPC.C("Out/mixed_tracks_display.root","ambiguous")'
root -l 'Analyzer/exe/src/DisplayTPC.C("Out/mixed_tracks_display.root","trackClusterPurity < 0.8 && trackNClusters >= 20")'
```

The display scans the saved tree once per condition. **Event** wraps through entries with matches. **Track** wraps through matching tracks in that event. The full event remains visible, so you can click another track for context. **Ties / All** switches between unresolved ownership and ordinary browsing. At the ROOT prompt, use these commands to change the selection or inspect a track.

```cpp
tpc_view::Filter("ambiguous")    // trackClusterOwnerID < 0
tpc_view::Filter("disagree")     // trackClusterOwnerID != trackElectronOwnerID
tpc_view::Filter("nTracks >= 15 && trackClusterPurity < 0.7")
tpc_view::Explain()              // Every contributor and each layer's winning ID
tpc_view::Filter()               // Clear the condition at the current event
```

Use a ROOT tree formula returning one value per reconstructed track or a scalar for the whole event. A scalar selects every track in a passing event. Invalid or empty results leave the current display unchanged.

Ownership requires saved electron-mode votes. An unresolved track has a tie for first place or no winning clusters. It can still have a unique electron winner. Low purity alone does not imply a tie. In filtered views, blue circles and orange squares identify the two leading cluster owners, gray triangles mark other owners and crosses mark unresolved clusters. The zoom centers near a change between the two leaders. The side panel compares their cluster votes, electron counts and Geant4 ancestry. Electron counts order tied rows for display only.

## Code layout

- The ROOT macros in `exe/src/` handle arguments, opening views and saving output. `Analyzer/bin/TPCTrack` also manages live previews and batch reconstruction.
- `include/LoadAnalyzer.hh` loads the shared implementations once per ROOT session. Keep persistent canvases and callbacks in `src/` so they survive repeated macro calls.
- `include/TPCAnalysisManager.hh` declares the event, fit and finalization stages. `src/TPCHelixTrack.cc` initializes seeds and `src/TPCTrackFit.cc` fits them.
- `include/TPCPatternRecognition.hh` declares both finders. Their algorithms remain in `src/TPCHoughTransform.cc` and `src/TPCTrackFollowing.cc`.
- `src/HitView.cc` and `src/TrackView.cc` draw simulated and reconstructed events. `src/ClusterInput.cc`, `src/ClusterOverview.cc` and `src/ClusterInspector.cc` handle the cluster monitor and diagnostics.

## Processing one event

`TPCAnalysisManager::Process` accepts a `TPCEvent` containing pad hits. `Run` handles ROOT files. All stages use event-local vectors. Pattern recognition and fitting use pad measurements only. `TPCEvent::Associate` assigns truth after finalization and stores cluster quality in `TPCHelixTrack::truth`.

1. **Clustering.** `TPCHitClustering` walks the signed rows in `../include/LAMPSPadGeometry.hh`. Each layer wraps from the last positive row in one sector to the first negative edge of the next, including 8 to 1. The gaps inside layers 38–41 remain open. Two hits link if they occupy the same or adjacent pads on one layer and their absolute Z difference is at most `maxZSpan` (default 15 mm). Every connected group forms one cluster. A chain may span more than the cut and can include several samples on one pad. Coordinates use deposited-energy weights. Nominal errors propagate independent rectangular pad widths (3.5 and 10.5 mm) and a configurable 1 mm single-pad Z uncertainty. These are initial estimates, including for clipped pads.
2. **Pattern recognition.** `following` starts in the outer layers, prioritizes isolated seeds and predicts azimuth and Z inward. `hough` votes for circles through the beam axis in tangent-angle and signed inverse-diameter space, then tests straight lines in transverse arc length versus Z. `hybrid` pools both sets of proposals before selecting tracks. Implement `TPCPatternFinder::Propose` and `Name` to add a method with `recognition.Add()`. Finders leave ownership to the common selector. It ranks by length in clusters and seed residual, rejects duplicates and reinitializes candidates after removing claimed clusters.
3. **Secondary search.** `TPCSecondarySearch` takes only unassigned clusters. Each pair of trial endpoints defines a chord. Intermediate layers vote for its signed sagitta, the displacement of the arc from the chord at its midpoint. The circle center can lie anywhere along the perpendicular bisector. Votes require agreement in both transverse radius and Z along the arc. The common selector ranks these candidates separately and appends accepted seeds after all first-pass tracks. The `tracking` metadata records `secondarySearch=secondaryHough` or `secondarySearch=off`.
4. **Track fit.** `TPCTrackFit` calls `TPCHelixTrack::FitChi2` on every seed from both passes. ROOT Minuit2 fits all five helix parameters jointly, keeping cluster membership fixed.
5. **Finalization.** `TPCFinalization` runs optional removal followed by optional assignment before truth association. It preserves track indices and pattern flags. Each failed refit retains the last valid track.
6. **Energy-loss correction.** When enabled, the backward Kalman pass uses the final cluster list before truth association.

The default search requires six distinct layers with at most two missing layers per step. It assumes one cluster per layer on an outward arc. Looping tracks can yield separate seeds. Short, displaced or nearly straight trajectories may be missed or have poorly constrained radii. Adjust `recognition.options` and `clustering` on the manager before calling `Run`.

## Iterative resolution fit

`track.Resolution(cluster, readoutZ)` returns `sigmaXY` and `sigmaZ` in mm. The implementation in `src/TPCResolution.cc` uses the incidence angle at the projected cluster, absolute dip and distance from the readout plane. It includes the observed drift dependence from diffusion and pad sampling. The nominal cluster covariance branches remain unchanged.

The default model (`geometryV1`) uses 154 joint bins from the [position study](#single-cluster-position-resolution) of mixed proton and pion events in electron mode. At the bin means, fit each variance by minimizing `Σ n (predicted variance / measured variance − 1)²`, where n is the bin population. The population-weighted RMS fractional differences in width are 5.2% transverse and 6.9% longitudinal. The model caps incidence at 45°, dip at 75° and drift at 1200 mm. Check the calibration again for other gas, pad or smearing settings.

Minuit2 minimizes `Σ [(Δr / σXY)² + (Δz / σZ)²]`. Here Δr is the circle-normal residual and Δz uses the same XY projection. The fitter initializes the widths from the seed and freezes them during each minimization. After each pass it recomputes all widths. It stops when the largest relative change falls below 0.1% or after six passes. `trackFitIterations` counts passes. If the limit is reached before convergence, the last valid fit is retained with `trackFitConverged=0`.

The `TRACKING.Resolution` setting scales both widths. With `TRACKING.AdaptiveResolution=false` it sets the common coordinate uncertainty in mm for the single-pass closest-point 3D fit.

```sh
Analyzer/bin/TPCTrack Out/mixed.root -o adaptive.root
Analyzer/bin/TPCTrack Out/mixed.root -o constant.root --set TRACKING.AdaptiveResolution=false
```

`RefitTPC` and the leave-one-out estimator read the fit model and settings from the `tracking` metadata. Files without a model tag use the original constant resolution. Re-run tracking to apply the new model to earlier data.

Compare `trackSeedChi2` and `trackChi2` using the same final weights. Each fit has `trackNdf = 2N − 5` for N clusters. A successful minimization sets `trackFitted=1`. On failure the seed is retained with `trackFitted=0`, `trackNdf=0` and `trackChi2=NaN`.

## ROOT output

The `tree` has one entry per input event in the same order, including empty events. File objects `input` and `tracking` identify the input and configuration. The counts are `nHits`, `nClusters` and `nTracks`. Vectors use zero-based indices.

- Available `gen*` branches are copied event by event, including mode, seed, multiplicity, PDG codes, track IDs, production vertices and momenta.
- For smeared electron-mode data, `SmearedTPCowner*` preserves every pad contribution. The compact `G4Track*` table retains primaries, tracks created by Geant4's `Decay` process and all contributors to retained pads. This includes neutral decay intermediates and missed daughters. Look up rows by `G4TrackID`. Rerun tracking on older simulation files to include the decay records.
- `clusterOwnerID`, `trackClusterOwnerID` and `trackElectronOwnerID` give the voting results in cluster or reconstructed track order. The [cluster quality branches](#per-track-cluster-quality) use the same track order.
- `hit*` follows input pad order. `hitNElectrons` is −1 when unavailable. `hitCluster` indexes the owning cluster.
- `cluster*` includes position, energy, layer, size, nominal XYZ standard deviations, XY covariance and a sector mask with bit `sector-1` set for each participating sector. `clusterTrack` is −1 for unassigned clusters.
- Each track owns the next `trackNClusters[i]` entries in flattened `trackClusterIndices`, ordered from inner to outer layer. `trackMethod` identifies the winning proposal. `trackSeedRms` combines radial and longitudinal residuals in mm.

For transverse arc length `s` in mm measured from the XY projection of the innermost assigned cluster, use

```text
phi = helix_phi0 + helix_sense * s / helix_r
x = helix_cx + helix_r * cos(phi)
y = helix_cy + helix_r * sin(phi)
z = helix_z0 + s * tan(helix_dz)
```

Positions and radii use mm. Angles use radians. Positive sense is counterclockwise. The pitch angle `helix_dz` is measured from the XY plane. `trackEdep` sums all assigned cluster energies in eV. `trackLength` measures the 3D helix span in mm between the first and last XY projections. Only [`trackdEdx`](#specific-energy-loss) uses the lowest 80% of cluster energy losses per unit path.

## ROOT macro tests

From the project root or `build/`, run the checks in ROOT.

```bash
root -l -b -q Analyzer/tests/TrackingTest.C Analyzer/tests/DisplayHelixTest.C Analyzer/tests/PerformanceTest.C
```

For an optional CTest report, register the same macros and run them.

```bash
cmake -S Analyzer -B Analyzer/build -DBUILD_TESTING=ON
cmake --build Analyzer/build --parallel
ctest --test-dir Analyzer/build --output-on-failure
```
