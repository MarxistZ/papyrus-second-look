# Local holdout plan · 29 December 2026

Written after development on PHerc0139 w036 and w048, before scoring the held-out turns. This is a local record, without an external timestamp. The inventory, masks, dimensions and CT crop sizes of other turns were examined to plan storage and prevent overlaps. No hidden-position performance on those turns informed the solver. There are no learned weights.

**Question.** When a tracer removes a suspect area of a TIFXYZ chart, can two flanking charts in the same CT frame predict the missing surface more accurately than interpolation in the target alone and than aligning to the midpoint of those same flanks?

**Cases.** One target and two adjacent turns per triplet. Development: PHerc0139 w036, w048. Evaluation: PHerc0139 w026, w032, w042, w055; PHerc0172 w056, w068, w080, w092; PHerc1667 w029, w032, w035, w038. No file is reused between triplets. PHerc0172 and PHerc1667 are entirely held out. The two farther scrolls have different imaging and tracing histories. Numbers within a scroll are correlated, and a guide may have influenced its neighbor in the original tracing process. The reference is a released mesh, not independent human truth.

The PHerc1667 2.399 µm grids are subsampled by retaining every third row/column from index zero, including on the guides, before any masking or fitting. The resulting nominal steps across the three specimens are 187.24, 158.2 and 143.94 µm, respectively. All source charts are from the public bucket; this experiment uses no training or excluded 3D Ink Prize volume.

For each target, draw 75 nonoverlapping local windows (including measured collars) in a seeded random order. Only valid footprints qualify; no selection by known curvature, CT appearance or guide coverage. In order, cycle through:

1. 23 × 23 missing square (529 sites).
2. 11 × 31 missing strip (341).
3. Oblique opening in a 25 × 25 box (497).
4. A 10 × 25 one-sided extension given four previous rows (250).
5. Small 7 × 7 hole (49).

`sampling.py` specifies every coordinate, including the irregular contour and seed. A four-site frame is visible around each interior hole. Every missing XYZ is replaced with `(-1,-1,-1)` before fitting. The solver only receives the masked crop, mask, spacing and two guides. It sees no intact target, full target normals or CT. All outputs are rounded to float32 and all anchors must remain exact.

**Primary.** All three large interior shapes pooled (540 cases), including holds and minimizer iteration limits. Per hole take the mean absolute dot product of displacement with the *held-out* unit surface normal, in micrometres. Average holes equally; all twelve target turns have equal weight. Compare `guided` to the strongest measured alternative across this pool, with particular attention to `mid_elastic` (same guides, same shape model, no boundary correction) and `elastic` (same estimated local metric without guides). Show every comparator. A reduction in normal error can trade against tangential misregistration: report Euclidean error, counts exceeding 100 µm normal error and orientation reversals. Grouped resampling is descriptive, paired by turn within each of three fixed scrolls. Report each specimen separately. No inference to all scrolls from three specimens.

**Secondary.** Report small holes and unsupported one-sided panels separately. The latter have no closed boundary, so native-style inpainting and chord interpolation are inapplicable. Keep the risk checks separate from the primary estimator score: evaluate all cases, then show what would actually be offered for review. Review is not an automatic approval.

**Physical checks.** Use real, withheld CT for the first square window on each of 12 targets and the first panel on the third target of each scroll, subject to download feasibility. Use native XY slices on PHerc0139 and PHerc0172 and a 4× pyramid level on PHerc1667. Show the same fixed-Z section for each method and surface-aligned CT texture. Compare 5-sample CT profiles at corresponding hidden UV pixels to the released chart's render. The test is render agreement, not ink accuracy. Also inspect three existing inter-wrap order conflicts on the two development turns (`regions.py`), with the suspect region removed and re-estimated. The original center is not a reference there. Neither the correct sheet nor which chart is at fault is known. Report counterexamples; no claim of added readable area from these examples.
