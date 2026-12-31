# Working on LAMPSMC

## Where to edit

- **Simulation** uses `LAMPSMC.cc`, `include/` and `src/`. [param/config.conf](../param/config.conf) selects the simulation parameters.
- **Analyzer** keeps executable entry points in `Analyzer/exe/`, reusable code in `Analyzer/include/` and `Analyzer/src/`, and tests in `Analyzer/tests/`. Start with [Analyzer/param/default.conf](../Analyzer/param/default.conf) for runtime settings.
- **Pad geometry** comes from [LAMPSPadGeometry.hh](../include/LAMPSPadGeometry.hh). Keep `LAMPSPadLookup.C` independent of simulation and tracking.

## Build and verify

Run the relevant commands from the repository root after configuring the builds as described in the [README](../README.md#1-how-to-compile).

```sh
cmake --build build --parallel
(cd build && ./LAMPSMC --check-config)

cmake --build Analyzer/build --parallel
ctest --test-dir Analyzer/build --output-on-failure
```

For changes to ROOT branches, check both the producer and its readers. Use fresh output names to preserve existing runs. See the [Analyzer README](../Analyzer/README.md) for example commands and the [ROOT reference](../Analyzer/ROOT.md) for branch definitions.

## Figures

The [repository plotting guide](PlotStyle.md) preserves the shared conventions for checkouts without the local `agents/shared` link. Keep project-specific changes here and use [AnalyzerPlotStyle.hh](../Analyzer/include/AnalyzerPlotStyle.hh) for common drawing code.

Respect [visual.param](../Analyzer/param/visual.param) for color maps. `Palette default` keeps ROOT's palette. To check another palette for one run, add `--set VISUAL.Palette=kRainBow`. Inspect the exported figures in `Analyzer/out/<program>/figs/` and compare bin contents after style-only changes.
