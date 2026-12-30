# A chart ending can meet an existing trace

**None of 34 CT-supported extensions cleared all checks.** An empty chart cell can
still map to a location where a distant part of the same chart has already
been traced. Two overlapping panels passed the checks against both adjacent
turns. Both intersected the original target. The new check blocks them in
this experiment. The [current exporter](../USAGE.md) now applies this
additional veto. The earlier benchmark remains unchanged. See the
[follow-up with additional CT](REAL_EXTRA.md) for the previously uncovered regions.

![Registered sections through a collision with the published w035 mesh](natural-results/audit/PHerc1667_w035_s1_r1353_c1590_right_crossings.png)

## Reproduce the failure

On **PHerc1667 w035**, inspect native rows **1353–1373**. At columns
**1590–1593** all 84 vertices are measured. At **1594–1601** all 168 entries
are `(-1,-1,-1)` in the downloaded chart. Transposing this rectangle puts
the four measured columns at the top of the 12 × 21 input. No vertex was
hidden. The adjacent guides are w034 and w036. The experiment uses the
native chart pitch here (47.98 µm) and level-2 CT (9.596 µm/voxel).

The geometric proposal crossed neither guide. The locked CT correction
moved the 168 proposed sites by a mean of **9.61 µm**, maximum **20.58 µm**.
It also crossed neither guide. Yet the proposal ran into measured cells
elsewhere on w035. In the first example the intersected native cells
start in columns **183–191**, over 1,400 columns from the first absent column.
The following counts are **affected proposed quads**;
each row has 160 touched quads. Both choices of diagonal on each surface
gave the same affected-quad counts in these examples.

| Native start (row, col) | Geometry vs guides | CT step vs guides | Geometry vs w035 | CT step vs w035 | Decision |
|---|---:|---:|---:|---:|---|
| 1353, 1590 | 0 | 0 | 10 | 16 | HOLD |
| 1354, 1590 | 0 | 0 | 18 | 23 | HOLD |

The starts share **160 of 168** absent positions. They describe one local
failure. The [cell pairs](natural-results/audit/witnesses.csv) identify
exactly which measured cells are involved. Each row records a proposed
local quad and a published native quad by their zero-based top-left indices.
Multiple published cells can meet the same proposed quad. The
[surface and profile view](natural-results/audit/PHerc1667_w035_s1_r1353_c1590_right.png)
shows why a plausible CT resampling alone cannot resolve the ambiguity.
The same CT informed the correction. The measured displacement describes the
change in each proposal. No reference is known at the missing indices.

The XY figure is a failure illustration selected after the geometry check.
At each integer level-2 Z through the panel, intersect the NW–SE triangle
sections of the proposals with the published surface around the affected
cells. Of 19 levels with a crossing and complete display coverage, show the
first, middle and last (7241, 7250, 7334). Each row repeats the identical
scan section with the same contrast. The surface figure uses bilinear chart
interpolation, and its lower strips use the original fitting normals at
three fixed local columns. The chart is transposed, so the outward direction
is down the surface view and left to right in the profile strips.

## What was searched

The [local plan](NATURAL_PLAN.md) preceded the search. Of 63 pinned charts,
43 had both immediate neighbours in the two caches. We checked all four
directions inside each target. At stride three we also checked **every**
intervening native entry. There was no extension beyond the file boundary
and no artificial masking. At each step the counts refer to overlapping
placements, never independent samples.

| Scroll | Stride | Valid panel starts | Runs | Fitted | Original geometry pass | Also clear of target | Complete CT | Guide checks before and after CT | Final |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PHerc0139 | 1 | 1,039 | 102 | 199 | 0 | 0 | 0 | 0 | 0 |
| PHerc0172 | 1 | 462 | 68 | 134 | 2 | 2 | 0 | 0 | 0 |
| PHerc1667 | 3 | 84 | 15 | 29 | 0 | 0 | 0 | 0 | 0 |
| PHerc1667, native supplement | 1 | 10,518 | 759 | 1,740 | 41 | 29 | 34 | 2 | 0 |

An independent min/max filter implementation checked all **166,202,294**
oriented placements. The selected 2,102 edge panels included every start
whose anchors could be sampled from the caches. Only 44 had cached anchors,
all native PHerc1667. Full coverage of the geometric proposal with the
locked six-voxel margin was available for **34**: one on w029, 20 on w030
and 13 on w035. These are just three runs of overlapping starts. All 34
supplied signal and were run, including the 32
previously held. In the full edge sample 64 panels fell outside the CT
margin and 2,004 lacked one or more chunks. No unavailable data were filled.

Separately, six enclosed components were found on the native grids. Five
met the input constraints; the w040 component on PHerc0139 lacked an isolated
opening with the required collar. Two of the five passed geometry on
PHerc0172 (w068, one point; w070, four). None had the full CT request.
The earlier w068 illustration used different sample locations. One of the
seven chunks required for its locked fit is absent from the caches.

**Post hoc checks.** After the two w035 proposals approached measured
vertices elsewhere on w035, we added a strict intersection test with all
intact native quads of the original target, including distant UV regions.
We reran the screen, retaining every previous veto. We applied this extra
test to all 45 geometry passes (43 panels, two enclosed) and all 34 complete
CT cases, 77 distinct trials in total. It catches **12 of the 43** previously
passing panels, including both with CT. The 12 arise from seven runs on
PHerc1667 w032, w034 and w035. A second implementation enumerates
overlapping boxes directly, without the spatial index, to locate the two
w035 cases using the same triangle predicate. The test excludes coplanar
and grazing contact. Native-vertex and triangle distances are diagnostics;
only strict crossings trigger this additional veto. Distances below a voxel
describe the numerical meshes and are not physical resolution estimates.
This is a geometric safeguard; physical sheet identity remains uncertain.

After seeing no PHerc0139 passes, we also fitted all 1,223 previously
unsampled overlaps at the original study strides (840, 328, 55 by scroll).
Only one more passed the original geometry checks, an overlapping PHerc0172
w059 start. None had complete CT. This supplement is separate from the
planned sample above. No PHerc0139 panel passed among all 1,039 starts.

## Offline replay and records

Use the [repair environment](../repair/REPRODUCE.md) and the two populated
input caches described by `repair/sha256.json`, `scanfit/mesh-sha256.json`
and `scanfit/scan-sha256.json`. Run from the repository root with one CPU
thread. All three commands reject an existing output directory. They read
only locally verified data, make no network requests and write no chart.

```sh
python -B scanfit/natural.py --original cache --followup fresh-cache --out study
python -B scanfit/natural_audit.py --original cache --followup fresh-cache --study study --out audit
python -B scanfit/natural_overlaps.py --original cache --followup fresh-cache --out supplement
```

* [Inventory](natural-results/study/inventory.json), [charts](natural-results/study/charts.csv),
  [direction counts](natural-results/study/directions.csv), [every start](natural-results/study/windows.csv),
  [selected trials](natural-results/study/trials.csv), [supplement](natural-results/supplement/overlaps.csv).
* [Summary](natural-results/audit/summary.csv), [checks and plotted locations](natural-results/audit/checks.json).
  `geometry_pass` and `guide_ct_pass` retain the first decisions.
  `geometry_after_target` adds the intact target test to geometry alone.
  `ct_review` requires CT signal, nonzero movement and both stages clear of
  all vetoes. Blank diagnostics indicate an unrun test. `max_shift` and
  `mean_shift` describe the bounded full step; use `actual_mean_um` and
  `actual_max_um` for the applied half-step.
* [Run record and digests](natural-results/record.json). The results include
  no raw CT blocks, fitted charts or accepted labels. The first two scripts
  repeat the search and audit; the third writes the separate overlap check.
* [Exact CT keys and byte budgets](natural-results/study/requests.json).
  The least costly missing panel requests passing the additional check in
  this sample are **PHerc0172 w059 (25, 452), up: 12 chunks, 24 MiB** and
  **PHerc1667 w012 (960, 753), right: two chunks, 4 MiB**. PHerc0139
  **w040 (27, 263), up: 11 chunks, 22 MiB** is a held diagnostic only:
  weak or conflicting guides. Additional CT cannot lift that veto.
  Budgets are raw 128³-byte chunk counts, excluding transfer overhead. No
  availability or signal in a missing chunk is assumed.

## Credit

Original code and documentation: [MIT](../LICENSE). CT, charts, derived
measurements and figures: Giorgio Angelotti, Stephen Parsons, Sean Johnson,
Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone,
Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef
Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of
Herculaneum Papyri*. Vesuvius Challenge. [Source](https://scrollprize.org/data)
· [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)
· [Provenance and inherited geometry](../repair/DATA.md). Changes include
cropping, resampling, contrast adjustment, annotation, fitting and geometric
measurements for noncommercial research. No endorsement is implied.
