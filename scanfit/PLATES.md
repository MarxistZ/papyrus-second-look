# Inspecting the CT half-step

The CT correction reduced mean absolute normal error in **27 of 28 one-sided extensions** (51.39 to 43.76 µm) and **9 of 14 interior holes** (13.25 to 11.90 µm). These averages give each case equal weight within its task, including holds. The three masks in each row overlap or share anchors. They come from 14 windows on seven target charts.

**Review still matters.** Only 14 extensions passed both sets of checks. Four of those 14 still contained errors over 100 µm. One of them, [D](plates/PHerc0172_w071_001_top.png), accounts for 80 of the 91 such sites among eligible extensions.

![All paired changes in mean normal error. Negative values favor the CT half-step. Open circles indicate holds. Letters A through F identify the illustrated cases.](plates/index.png)

## Reading the plates

Read across: **guided geometry**, **CT half-step**, **hidden reference**. The third column uses the existing trace withheld from the fit. Compare the fiber patterns below the white dashes (inside the box for E). The rings mark the two ends of the enlarged XY section. Each column uses the same slice, crop and contrast. Cyan follows each estimate; dashed gold follows the hidden trace.

The lower maps show the absolute component of each vertex error along the hidden trace's local normal. Gray marks known sites. The color scale saturates at 100 µm; the peak and counts use uncapped errors. The mean covers **every hidden vertex**, including those outside the XY detail. Changes use unrounded scores before display rounding.

The trace is a geometric comparator. Its own sheet identity can be uncertain, and CT texture is also an input to the refinement. Visual agreement alone cannot establish the correct layer or demonstrate readable text.

### A. PHerc0139 · w039 · top 000

First eligible edge on this scroll. All four preceding w029 edges were held, so this selection skips the harder review decisions. The cyan curve moves toward the reference in the central section. A gap remains, and error increased at 47 of 168 sites.

![A: PHerc0139, top edge. Mean error fell from 28.46 to 19.01 µm. The estimate remains separated from the trace at Z 7470.](plates/PHerc0139_w039_000_top.png)

### B. PHerc0172 · w059 · top 000

The first scheduled edge was eligible. This rule favors early windows and excludes held fits. Here the mean fell by 3.78 µm while the peak **rose** from 63.6 to 76.1 µm.

![B: PHerc0172, top edge. Mean error fell from 26.62 to 22.84 µm; 67 sites worsened.](plates/PHerc0172_w059_000_top.png)

### C. PHerc1667 · w012 · top 000

The first scheduled edge was eligible. Only **one** target chart on this scroll entered the study. On the right of the XY detail the corrected curve tracks the dashed trace more closely. Four errors over 100 µm fell below the threshold, while 21 sites worsened.

![C: PHerc1667 at CT level 2. Mean error fell from 47.60 to 33.93 µm, with a residual gap at the right of the XY detail.](plates/PHerc1667_w012_000_top.png)

### D. PHerc0172 · w071 · top 001

Largest increase in mean error among the 28 extensions, selected by outcome. Both fits passed the checks. The peak fell, but 101 of 168 sites got worse and the count over 100 µm rose from 75 to 80. The central slice shows only part of the error near the free edge.

![D: the one extension with a higher mean error, 91.84 to 94.97 µm. The error maps show a broad band above 100 µm.](plates/PHerc0172_w071_001_top.png)

### E. PHerc0172 · w071 · interior 001

Largest increase among **all 42 cases**, also selected by outcome. This hole shares D's source window. Error rose at 130 of 169 sites. At Z 6266 the 0.9 mm view would require an unplanned CT block (level 0, ZYX 48/21/54). All three views use the same centered **0.8 mm** crop instead. The surface views and scores retain their full support.

![E: an interior hole in D's window. Mean error increased from 10.36 to 16.32 µm. The XY crop is 0.8 mm wide.](plates/PHerc0172_w071_001_interior.png)

### F. PHerc0139 · w029 · bottom 000

First of the three held extensions that passed the second check. This deliberately selects a change in the local decision. The number of touched quads flagged for a guide intersection fell from two to zero. **The original hold remains binding.** Even with the close match in this slice, 24 sites exceed 100 µm.

![F: PHerc0139, bottom edge, retained hold. Mean error fell from 43.05 to 37.93 µm.](plates/PHerc0139_w029_000_bottom.png)

## Selection and image construction

- These are retrospective illustrations. [The schedule](windows.json) orders scrolls, turns and windows numerically, with top before bottom. [The script](plates.py) applies the six rules above to the full [results](fresh.csv); ties go to the earlier case. Use the full comparison to assess frequency.
- [The follow-up](fresh_test.py) masks target coordinates, fits `guided`, then applies `locked` to produce `flow`. This half-step takes half the bounded CT correction. The CSV method named `half` is a separate geometric blend. The plotter builds the views **after** both predictions and checks. No display crop, marker or intensity adjustment enters either fit.
- **Surface CT:** one trilinear sample at zero depth on a bicubic chart grid, with 22 subdivisions per step for display. Columns increase rightward. In top-edge panels the original rows increase upward because the fit reverses them; in the other panels they increase downward. The surface bar uses nominal chart spacing. The CT pitch is 9.362 µm for PHerc0139 and 7.910 µm for PHerc0172 at L0. PHerc1667 uses every third chart vertex and L2 CT: divide native XYZ by four, giving 9.596 µm per displayed scan voxel.
- **XY:** round the median Z of the geometry prediction's hidden vertices at the displayed level. Intersect that plane with triangles on the dense chart grids (upper left to lower right diagonal). Use the geometry cut's principal axis, oriented toward increasing columns, and center its projected bounding box. The angle gives screen right, measured from scan +X toward +Y. All panels use the same unaveraged, in-plane rotated section. The XY bar uses the physical scan pitch.
- **Support:** start at 0.9 mm wide and shrink by 0.1 mm at fixed center and aspect ratio until every interpolation neighbor is in the [follow-up chunk plan](chunks.json). Only E needed a reduction. All six surface grids fit inside that plan. D uses three blocks and F uses one from other scheduled cases for display only. The plotter fails on missing or altered planned files. It preserves stored zeros and supplies no replacement values.
- **Intensity:** one linear mapping per plate, clipped at the pooled first and 99th percentiles of the three surfaces and one copy of the XY image. The [manifest](plates/manifest.json) records the limits, zeros in that order, level, XY center, axes, support, display-only blocks and image digests. Contrast can differ between plates.

## Offline checks and rebuild

Use Python 3.12 with the [pinned dependencies](../repair/requirements.txt) from the repository root. The first check needs no CT cache. The other commands use a populated follow-up cache named `fresh-cache`; the output directory must be new.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -B scanfit/plates.py --check scanfit/plates
python -B scanfit/plates.py --cache fresh-cache --out plates-rebuilt
python -B scanfit/plates.py --cache fresh-cache --check scanfit/plates
```

The quick check validates the complete schedule, selection, table and manifest digests, PNGs, decoded pixels and credits. A rebuild verifies the frozen mesh and CT inputs, replays the six fits, checks unchanged anchors, vetoes, crossing counts and errors (0.01 µm tolerance), then regenerates all seven figures. It also checks three samples per view against individual ZYX bytes in the cached blocks. The last command requires exact agreement with the published view metadata and decoded pixels. Different numerical libraries or font rasterizers can affect exact reproduction.

## Credit

Source data: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge. [Source](https://scrollprize.org/data) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The derived figures and measurements retain these noncommercial terms. Changes include masking, fitting, cropping, interpolation, contrast adjustment and annotation. See [data provenance](../repair/DATA.md) and [chart identifiers](triplets.json). The original plotting code uses the repository's [MIT license](../LICENSE).
