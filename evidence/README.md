# Independent numerical audit: chart repair and CT profile flow

**30 December 2026 · offline review.** The strongest follow-up result is the one-sided test. Adding CT reduced mean absolute normal error by **7.63 µm (14.84%)** relative to the same geometric fit. The two-panel average improved in all 14 windows and the four-panel average improved on all seven target turns. The evidence supports a change in agreement with existing traces. The intersection results and a severe error in a reviewable panel warrant prominent disclosure.

The follow-up table had SHA-256 `a1bc30a4a6d98145f2e544f95857a7c609e39cc85ccc99850c66dffc86266b04`. A separate implementation reproduced **all 210 score rows and all 84 guided/flow decisions**. Integer counts, local hold reasons, original holds and final eligibility matched exactly. The largest absolute difference on the recomputed numeric fields was below 5 × 10⁻⁹ at the recorded eight-decimal precision. The original geometric optimizer and its convergence flag are shared with the study. The CT correction, measurements and review tests were implemented separately.

## Findings in priority order

### 1. Keep the crossing and severe-error counterexamples beside the gain

Results below include all cases, including holds. N is mean absolute displacement projected on the hidden chart's unit normal. XYZ is mean Euclidean displacement. Means weight each case equally within its task. A crossing counts once per affected target quadrilateral if either guide is pierced under any tested pair of diagonals.

| Task and method | N (µm) | XYZ (µm) | Sites >100 µm | Cases with crossings | Affected quads | Eligible to inspect |
|---|---:|---:|---:|---:|---:|---:|
| Interior · geometric | 13.247 | 14.043 | 0/2,366 | 1/14 | 44/2,744 | 12/14 |
| Interior · CT | 11.899 | 12.759 | 0/2,366 | 1/14 | 68/2,744 | 12/14 |
| One-sided · geometric | 51.387 | 57.240 | 525/4,704 | 14/28 | 154/4,480 | 14/28 |
| One-sided · CT | 43.761 | 49.864 | 444/4,704 | 11/28 | 184/4,480 | 14/28 |

- Both tasks have **more crossed quads** after CT. `PHerc0172_w083_000_bottom` improved from 14.13 to 10.14 µm while crossings rose from 16 to 54; it remained held. The same window's interior changed from 44 to 68 crossed quads. Neither method had a reversed triangle against the reference in either task. Orientation, crossing and accuracy measure different properties.
- `PHerc0172_w071_001_top` passed both reviews and worsened from 91.84 to 94.97 µm. The count above 100 µm rose from 75 to **80 of 168**, with a CT maximum of 295.93 µm. On that same window the interior worsened from 10.36 to 16.32 µm. The panel accounts for 80 of the 91 large CT discrepancies across the 14 reviewable panels. Four of those 14 have at least one such error. Across the full panel set the largest CT error is 817.80 µm on the held `PHerc0172_w083_001_top`.
- For the same 14 reviewable panels, N fell from 39.42 to 30.49 µm and sites above 100 µm fell from 128 to 91. This is a selected subset. `PHerc0139_w029_000_bottom`, `PHerc0139_w039_001_bottom` and `PHerc0172_w059_001_bottom` pass local checks after CT but correctly retain the original hold. Counting local passes alone would incorrectly give 17/28. The older triage model was developed on larger openings; its score has no validation here.
- A separate crossing check on the **hidden released traces** found 102 affected quads in two interiors and 163 in five panels. The elastic midpoint had 14 in one interior and 114 in eight panels. These are retrospective diagnostics. Guide conflicts can predate a repair, and the test excludes grazing, coplanarity and self-intersections. Physical sheet identity remains unresolved.

### 2. Use the correct denominator and comparison

The draw has **14 windows on seven targets from three previously studied specimens**. Each 21 × 21 window yields a 13 × 13 interior omission and two 8 × 21 panels. The panels have disjoint hidden sites but share 63 anchor sites (rows 9–11). Each panel overlaps the interior by 52 hidden sites. Thus 505 scored positions per window represent 401 distinct hidden grid sites. Report the two tasks separately. Individual vertices, both panel directions and all 42 tasks cannot serve as independent replicates.

| Target | Interior N: geometric → CT (µm) | Panel N: geometric → CT (µm) | Panel N: elastic midpoint (µm) |
|---|---:|---:|---:|
| PHerc0139 w029 | 12.57 → 14.17 | 76.61 → 70.40 | 66.94 |
| PHerc0139 w039 | 12.64 → 10.57 | 39.90 → 30.70 | 35.71 |
| PHerc0139 w051 | 11.71 → 10.79 | 30.74 → 25.09 | 30.32 |
| PHerc0172 w059 | 13.42 → 11.39 | 28.82 → 22.19 | 36.25 |
| PHerc0172 w071 | 13.62 → 16.24 | 56.85 → 50.77 | 42.85 |
| PHerc0172 w083 | 11.94 → 8.03 | 79.51 → 72.80 | 91.01 |
| PHerc1667 w012 | 16.84 → 12.10 | 47.29 → 34.38 | 47.28 |

- **One-sided:** CT beat its own geometric starting point on 27/28 panels, with median gain 8.26 µm. The best panel control by pooled N was `mid_elastic` at 50.05 µm, ahead of `guided` at 51.39; `half` and `elastic` measured 84.23 and 143.17. Against `mid_elastic`, the CT result improved by **6.29 µm (12.57%)**, winning 20/28 panels and five of seven target means. No other CT-assisted method was tested in this table.
- **Interior:** CT improved N by 1.35 µm (10.18%), winning 9/14 cases and five of seven target means. PHerc0139 w029 and PHerc0172 w071 lost on average. Counts above 50 µm fell from 61 to 18. `half`, `mid_elastic` and `elastic` averaged 15.04, 15.68 and 15.70 µm. Removing the single PHerc1667 target reduces the mean gain to 0.78 µm.
- **Post hoc robustness:** omitting one target at a time leaves gains of 6.74–7.96 µm for panels and 0.78–2.01 µm for interiors. These are sensitivity ranges. The three specimens contribute 3, 3 and 1 target respectively; no inference to a population of scrolls is justified. Validity-only sampling favors already measurable regions. A deliberately hidden region on a complete chart differs from an actual tear.
- **Distance to the anchor matters:** mean CT panel N increased from 7.81 µm in the first missing row to 82.65 µm in the eighth (geometric: 10.52 to 90.16). CT improved 3,423 individual panel sites and worsened 1,281. Restricting the score to sites with central differences in both directions, excluding the free end row and two side columns, gave 45.41 → 37.75 µm and 26/28 improvements. This check was added during review.

### 3. Distinguish chart separation, scan reuse and reference masking

- The 21 follow-up charts share no turn within specimen, object key or mesh-file digest with the 42 old charts. All 1,082 old files and 456 follow-up files matched their manifests. The fresh cache contains 84 mesh files and 372 CT blocks (972,866,609 bytes combined). There were 21 all-zero old CT blocks and zero all-zero fresh blocks. An offline hash check cannot verify an earlier remote 404 or establish when a protocol was written.
- **Thirty PHerc0139 CT block keys occur in both caches.** The tuning and follow-up profile samplers both touched 28 of those blocks. Marking all eight integer corners of each trilinear lookup at all 13 depths found **zero common stencil voxels** between those runs; the supplemental and conflict screen also had zero common stencil voxels with the follow-up. Distinct follow-up windows did not share sampled blocks. The comparison covers flow lookups, including the collar. It does not account for every historical visualization, earlier tracing decisions or unrecorded exposure to these volumes.
- An independent summed-area calculation reproduced each seeded draw, including 120 old development and 900 old holdout windows. All 100 native stress-test footprints avoid earlier footprints and each other. Within each fresh target, both complete windows including collars are disjoint. The minimum distance between a hidden follow-up reference vertex and a sampled vertex of either guide was 5.92 µm. Shared tracing history and very close or intersecting guides remain possible.
- Each fit received a separately allocated `(-1,-1,-1)` mask with only visible coordinates copied in. Top uses rows 11 down to 0 and bottom uses rows 9 through 20, both with exactly four leading anchors. Only the base prediction determined the CT block plan; all case counts and per-specimen unions matched. Anchor bits were unchanged. The reference entered the error, reference-orientation and retrospective checks. No direct use of hidden coordinates in fitting was found. The released mesh may itself have been traced using these CT data or its neighbors.

### 4. Report actual units, signal handling and implementation details

- Errors use the XYZ displacement in native voxels times 9.362, 7.910 or 2.399 µm for PHerc0139, PHerc0172 or PHerc1667. Subsampling PHerc1667 at stride three changes the **mesh spacing** to 143.94 µm; its CT L2 samples use **9.596 µm per level voxel** and a factor of four for coordinates. Other nominal mesh steps are 187.24 and 158.20 µm at CT L0. The audit assumes the documented isotropic, scale-only alignment. It cannot establish physical registration from cached blocks alone.
- `profile_flow.py` applies a five-level-voxel tanh bound **before** the follow-up half step. The logged `max_shift` and `mean_shift` describe the full proposal. Use `actual_max_voxels` for the applied change: six panels slightly exceed 2.5 after float32 coordinate rounding, with maximum 2.50023818. Describe the applied bound as nominal. The first screen uses a full step and different regularization.
- `evidence()` tests the **smoothed** profile against 0.5. In this replay 553 of 764,106 raw trilinear profiles contained an exact zero, and 1,101 of 923,328 incident edges passed the smoothed support test despite a raw zero. An exact zero alone cannot establish a scan-mask boundary. Requiring all raw values as well as smoothed values to exceed 0.5 gave 11.891 and 43.761 µm, 68 and 183 crossed quads, and zero changes to final eligibility. This post hoc alternative is kept separate from the locked scores.
- A reporting issue in `fresh_test.py` was corrected after the replay: the three controls' blank review fields mean **not assessed**. The CSV is unchanged. The `flow` status `proposed` describes CT availability, independently of the review decision. The geometry CLI requires explicit bounds and input checks beyond the benchmark. The study's review count alone gives no assurance of exportability on full native charts.

## Relationship to the earlier evidence

All nine recorded original protocol hashes matched. The old primary table includes 540 large openings, 246,060 withheld vertices and 64.964 cm² of existing charts. Reaggregation gives N = 29.48 µm for `guided`, 36.13 for `mid_elastic`, and 32.55 for the later 50:50 control. Initial review allowed 283; the triangle veto left 233, of which 51 contained an error over 100 µm. The finer PHerc1667 test still favors `elastic` (24.62 vs 25.35 µm). The old CT render correlations, 0.5621 for `guided` and 0.4641 for `half`, cover 11 measurable scheduled squares. They describe the geometry-only proposals. CT is an input to the new flow study.

The 12 scheduled squares and three panels in the original CT check became **development data** for flow. Among 15 parameter combinations, 0.005 magnitude, 0.15 bending and a half step gave the smallest square mean (20.169 µm). The three panels favored a full step. The fixed follow-up used the half step for both. PHerc1667 w038 index 000 had no signal and stayed bit-identical; index 005 worsened from 26.79 to 38.42 µm under the first full-step settings and remains separate. All three development conflict examples lack a reliable center. The local plans carry no independent timestamp. No comparison establishes ink accuracy, readable text, field use, or newly unwrapped area.

## Replaying the current exporter

The [boundary survey](../scanfit/NATURAL.md) revealed a way to pass the guide tests while intersecting another part of the same chart. We therefore replayed **all 233 original large-gap offers** through the current geometry exporter. We masked each opening on the full evaluation grid, keeping the surrounding measured chart available for collision checks. PHerc1667 retains the original stride of three on all three charts. The 307 earlier holds were never promoted. This is a retrospective check on the same test data.

**232 review copies, one new hold.** The [per-case ledger](exports.csv) includes the number of intersecting quads and a digest of each exported float32 XYZ array. Reading back the three TIFF planes confirmed that exactly the selected vertices changed. The 232 copies filled 104,912 sites. Their mean absolute normal error was 19.48 µm, weighting copies equally. In 51 copies, 1,627 sites in total exceeded 100 µm. Selection explains why this subset has a lower mean than all 540 attempts. The [held-out inspection order](../triage/README.md) still caught 31 of the 51 cases within the first 60 slots.

**The extra veto caught a pre-existing conflict.** `PHerc0139_w032_031_strip` at row 118, column 13 had a mean discrepancy of only 17.22 µm and no site over 100 µm. Of its 384 affected quads, 77 in the concealed original intersect the rest of w032. The corresponding counts are 40 for the elastic midpoint, 53 for the 50:50 blend and 46 for rim correction. A low error can reproduce a problem already present in the reference. The exporter wrote no chart.

From the repository root, after downloading the [test meshes](../repair/REPRODUCE.md#2-fixed-geometry-experiment) to `cache`:

```sh
python -B evidence/export_check.py --cache cache --local-fit --out repeat-exports.csv
```

[The replay](export_check.py) checks the held case against the entire target index. Add `--maps` after [building the coverage worker](../USAGE.md#setup) to run `inspect_gap.py`'s full workflow and verify the decoded block counts, report, review copy and ranking eligibility. Use a new output file each time. All temporary charts are discarded after checking them.

Choose the comparison that matches your question:

- **Did the exporter save what this solver computed?** `--local-fit` fits the same masked benchmark crop a second time, outside the file export path, using the same solver. Every float32 bit in the saved crop must match. `local_*` fields score this rerun, including the held fit. `prior_*` fields retain the original benchmark values. The command reports output digest differences and fails on changed decisions. [Compare full runs on two platforms](linux-arm64/README.md).
- **Can I reproduce the archived scores?** Omit `--local-fit` to check the saved normal and XYZ means at 10⁻⁶ µm absolute tolerance, check severe-error and flip counts, and restrict the stored out-of-fold ranking without retraining. A different numerical environment can fail this check even with matching decisions.

## When a review copy is wrong

[Open the offline w055 comparison](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w055.html) · [Rebuild from public data](../USAGE.md#inspect-the-largest-error-that-passed-review-checks)

We deliberately chose the **largest single-site normal discrepancy** across the 232 exported large-gap copies, after scoring. It also had the highest case mean. In `PHerc0139_w055_016_strip`, 122 of 341 hidden sites had a discrepancy over 100 µm. Mean normal errors were 103.05 µm for rim correction, 94.62 for the elastic midpoint and 105.43 for the 50:50 blend. No strict crossing was detected against either guide, the rest of the target or between proposed cells. The recorded held-out ranking placed this strip third of the 66 review copies on PHerc0139.

At chart row 289, column 325, the deviation is **408.90 µm along the hidden normal** and 411.91 µm in 3D. Choose **Locate largest error** in the viewer. The hidden vertex rounds to XYZ `(4341, 2735, 6977)` and the proposal rounds to `(4316, 2771, 6980)`. The ruler measures 411.29 µm between those *voxel centres*. Both centres have corresponding coverage witnesses. These are differences from a published trace, whose own accuracy is unknown.

For this retrospective illustration we rounded the XY midpoint of the two positions to the nearest 128-voxel boundaries, and the Z midpoint to the nearest slice. We acquired [four additional blocks](failure/chunks.json) for display only, with [recorded digests](failure/scan-sha256.json). The geometry fit, all benchmark scores and the inspection order were already fixed. This illustration contributes no new independent case.

## Reproduction and scope

Use the pinned repair environment (Python 3.12, NumPy 2.4.6, SciPy 1.17.1, tifffile 2026.3.3), with a single CPU thread and both populated caches. Example from a directory containing `evidence`, `repair`, `scanfit`, `old-cache` and `new-cache`:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -B evidence/tables.py --repair repair --study scanfit --old-cache old-cache --cache new-cache
python -B evidence/replay.py --repair repair --study scanfit --old-cache old-cache --cache new-cache
```

Both programs read local files only and print their results. [tables.py](tables.py) checks the recorded inputs, reconstructs window draws and aggregates the tables. [replay.py](replay.py) imports `Guide` and `estimate` from the original `solver` module. [numerics.py](numerics.py) independently computes cubic grids, eight-corner CT interpolation, depth filtering, tensor-product bilinear differences, a dense positive-definite solve, reference normals, guide support, plate geometry and segment/plane intersections with barycentric area tests. The replay checks 210 fresh scores, 84 fresh decisions, 32 scored first-screen rows, 38 first-screen decisions and 15 locked sensitivity rows. It checks numeric fields to absolute tolerance 10⁻⁷ on this environment. Optimizer and floating-point differences on other systems may trigger a mismatch. The old 900-case table and render correlations were reaggregated; only the subset used for the CT study was refitted.

**Rights.** Original audit software and documentation: MIT, under the accompanying Papyrus Second Look licence. Data and derived measurements: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge. [Source and attribution](https://scrollprize.org/data) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Changes: subsampling, masking, interpolation, fitting, comparison and aggregation for noncommercial research. See the original repair data notes for possible EduceLab-Scrolls ancestry of PHerc1667 geometry. No raw samples are included here. AI coding assistance was used for this review.
