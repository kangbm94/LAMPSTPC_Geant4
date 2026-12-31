# Scientific plot style

Use these defaults when the shared Mac guide is unavailable. Follow the
user's requested style and the project's figure requirements. For visual
changes, preserve selections, binning, uncertainties and normalization.

## Drawing conventions

Prefer native ROOT graphics for ROOT-based work. With other plotting tools,
match the same frame, typography and series conventions where practical.

- Use a white background and a thin black frame. Draw inward ticks on all
  four sides. Put tick labels on the left and bottom. Disable grids,
  automatic titles and statistics boxes by default.
- Use ROOT font 132 or a Times-style serif for axes, legends and annotations.
  Start with five primary divisions per axis, label offset 0.01 and
  `TGaxis::SetMaxDigits(3)`. Increase divisions if the scale is hard to read.
- Use mathematical notation for variables and upright unit names. In ROOT,
  use TLatex such as `#it{E} (GeV)`, `#it{p}_{T} (GeV/#it{c})` or
  `#theta (deg)`. Label the vertical axis with the actual quantity and
  normalization. Use a per-bin-width label only when it describes the values.
- Use short, transparent, borderless legends. Place them in empty space or
  share one legend across panels. Keep text clear of points and error bars.
- For comparisons, match ranges and binning where scientifically appropriate.
  Use short panel labels such as (a) and (b). Explain omitted tails, log
  scales, fit regions and threshold lines when they affect interpretation.
- For two-dimensional density plots, label the color scale and leave room
  on the right. Use the same color range for panels that compare intensities.

| Role | Default appearance |
| --- | --- |
| Data or primary measurements | Black filled circles, marker 20, with the supplied uncertainties |
| Calculation, simulation or fit | Solid blue curve or histogram outline |
| Alternative model or component | Dashed red curve or histogram outline |
| Second measurement series | Open circles or squares, marker 24 or 25, in a distinct color |
| Threshold or reference | Thin dashed or dotted guide, labeled when ambiguous |

Keep the meaning of a style consistent within a figure set. Choose marker
shapes and line patterns that distinguish series in grayscale. Start with
line widths 2–3 and marker sizes 1.2–2, then inspect the exported size.

## ROOT layout

Margins and text sizes are fractions of the pad dimensions.

| Preset | Left, right, bottom, top | Title size | Label size | X, Y title offsets |
| --- | --- | ---: | ---: | --- |
| `single` | 0.20, 0.06, 0.16, 0.07 | 0.060 | 0.050 | 1.00, 1.20 |
| `pair` | 0.18, 0.07, 0.15, 0.055 | 0.070 | 0.057 | 1.00, 1.25 |
| `grid` | 0.16, 0.05, 0.16, 0.05 | 0.080 | 0.060 | 0.80, 0.80 |

Copy a preset to tune margins for a particular pad. Allow extra space for
subscripts, superscripts or long numeric tick labels. Draw histogram outlines
first and measurement points last. Keep the objects alive until the canvas
is printed. For objects local to a drawing helper, use `DrawCopy` for
histograms or `DrawClone` for graphs and legends. Use the drawn objects in
the legend and finish each pad with `gPad->RedrawAxis()`.

## Check the result

1. Run the project's drawing command and check for ROOT warnings or missing files.
2. Inspect the actual output at its intended size, including every PDF page.
   Check frame edges, notation, tick labels, legends, uncertainty bars and units.
3. Prefer vector PDF for publication and high-resolution PNG for previews.
   Keep the output names and formats expected by the project.
4. For presentation-only edits, verify unchanged analysis tables or bin contents.
   Report any checks that could not be run.
