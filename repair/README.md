# TIFXYZ repair with neighboring windings

Given a damaged surface and the two turns that flank it, this CPU tool proposes missing XYZ coordinates and writes a separate TIFXYZ copy for inspection. It needs no model weights, CT download or aligned UV grids to fit a patch. **Use it for a bounded opening in a traced winding, with both neighbors already mapped in the same scan.**

On 540 held-out openings in three Herculaneum scrolls, the method achieved **29.48 µm** mean absolute displacement along the recorded surface normal. That is **18.4% lower** than the best of seven original controls (36.13 µm), which uses the same guide data and optimizer. In a later check it was **9.4% lower** than a stronger 50:50 blend of two controls (32.55 µm). The known rim tells us how to correct unequal layer spacing.

[Run the 8 MB example](REPRODUCE.md) · [Method and assumptions](METHOD.md) · [All geometry results](results/summary.md) · [CT comparisons and failures](results/additional.md) · [Data and credits](DATA.md)

![First held-out square on PHerc0139 w026: reference, spacing objective, thin plate, elastic midpoint, 50:50 blend and rim correction, with XY sections](results/figures/PHerc0139_w026_000_square.png)

*First scheduled square, PHerc0139 w026. Top: surface-aligned CT and 1 mm bar. Middle: same XY plane at fixed Z; turquoise shows each mesh, gold the concealed trace. Bottom: error within the opening. The “VC3D loss” column uses an independent solver for its geometric objective. [All scheduled views](results/additional.md) include the cases where the proposal loses or is held back.*

## What changes

The halfway surface between adjacent turns can be several voxels off even at the measured boundary. Starting with a thin plate, the method measures this signed mismatch around the opening, continues it into the hole harmonically and subtracts it from the midpoint. A second solve fits the 3D surface while preserving the local length fields along both axes and diagonals. Fixed vertices are bit-preserved. An additional triangle test blocks export if the new region pierces either guide.

## Evidence

Development used two PHerc0139 targets. We fixed the [protocol](PROTOCOL.md) and [code digests](protocol.sha256) before scoring the other 12 targets, including two entirely different scrolls. The 900 non-overlapping windows include 540 large interior openings, 180 small holes and 180 one-sided panels. Every result is counted, including proposals withheld from export.

| Large interior openings | Thin plate | Elastic, no guides | Elastic midpoint | 50:50 blend | Rim correction |
|:--|--:|--:|--:|--:|--:|
| PHerc0139, 180 cases | 52.72 | 36.17 | 34.53 | 30.82 | **26.09** |
| PHerc0172, 180 cases | 37.32 | 26.58 | 26.40 | 22.54 | **19.00** |
| PHerc1667, 180 cases | 62.77 | 49.69 | 47.48 | 44.29 | **43.34** |
| Mean absolute normal error, µm | 50.94 | 37.48 | 36.13 | 32.55 | **29.48** |
| Mean XYZ error, µm | 57.61 | 41.41 | 39.99 | 36.29 | **33.26** |
| Sites over 100 µm normal error | 16.01% | 9.14% | 7.29% | 6.29% | **5.55%** |

The primary set hides 246,060 measured vertices covering approximately **64.96 cm² of existing charts**. The correction won 408 openings, tied one and lost 131 against the elastic midpoint. Against the [strongest additional control](results/additional.md#mixing-the-controls), it won 371, tied one and lost 168. The latter mean difference was 3.07 µm (descriptive paired-turn interval 2.07–4.06 µm). The gain was smallest on PHerc1667 and reversed on w038.

We also [ran the original VC C++ inpainting function](../native/README.md) on all 540 masked targets. It averaged 65.75 µm, with 435 converged Ceres solves and 105 usable iterates at the cap. Unlike the elastic midpoint it has no adjacent charts. The “VC3D loss” columns in this directory remain the earlier independent approximation (65.39 µm).

On the 11 scheduled square CT regions with measurable signal, mean render correlation was **0.562** for the correction, 0.464 for the 50:50 blend and 0.445 for the elastic midpoint. Mean absolute intensity error was 24.30, 27.67 and 28.45 respectively. The correction beat the blend on ten squares by correlation. The twelfth square was fully masked in the scan. No CT score is assigned to it.

![First held-out square on PHerc0172 w056, where the midpoint wins](results/figures/PHerc0172_w056_000_square.png)

*Counterexample: on PHerc0172 w056 the matching midpoint has higher CT correlation, 0.706 versus 0.574. Both estimates are visible at the same scale.*

![First held-out square on PHerc1667 w035 with a possible crossing hold](results/figures/PHerc1667_w035_000_square.png)

*PHerc1667 w035. The fit improves the CT correlation over the midpoint but the geometric review holds it. A higher score cannot certify that a proposed path stays on the intended sheet.*

### Limits that matter in practice

- The released charts can themselves be wrong or intersect. Unfiltered guided repairs crossed a guide in 299 of 540 large openings, versus 293 for the elastic midpoint. The original guide veto left **233 of 540** proposals. [Replaying those through the current exporter](../evidence/README.md#replaying-the-current-exporter) left **232** after the additional target check. In both groups 51 had at least one error above 100 µm. Always look at adjacent CT sections.
- The [three existing order conflicts](results/additional.md#existing-order-conflicts-on-development-turns) have no known correct center. Two are held. The third may move to another layer despite passing the checks. [Repeat all three and inspect the proposed alternative](../evidence/CONFLICTS.md). The current exporter also tests the intact target after [the natural-edge experiment](../scanfit/NATURAL.md).
- On the [12 unmodified target files](results/existing_holes.csv) we found only three fully enclosed missing components. The four- and 130-site gaps were held for fold or guide problems. The [one-site opening on PHerc0172](results/figures/existing.png) produced a review copy; it differs from the plate by only 0.14 µm. These released charts offer little direct evidence on large pre-existing holes. The intended workflow is replacing a bounded region removed by a tracer.
- At the primary physical grid spacing (144–187 µm), the method works best on large, surrounded holes. Little separates it from the guide-free elastic fit on small holes. On 100 additional **native 48 µm** PHerc1667 openings it lost to that fit, 25.35 versus 24.62 µm. Treat single-edge extensions as experimental.
- This is measured recovery of hidden **mesh coordinates** and their CT renders. No new text, ink improvement, native desktop integration or community adoption is claimed.

## Quick start

Use Python 3.12. After installing [the pinned dependencies](requirements.txt) in a virtual environment:

```sh
python download.py --split dev
python demo.py --work example
python tests.py
```

The example creates a masked input, a new `review.tifxyz` and a scored readback. For your own charts:

```sh
python repair.py target.tifxyz lower.tifxyz upper.tifxyz \
  --box 56 38 31 31 --shape-zyx 20974 6621 6621 --out review.tifxyz
```

Replace the dimensions and box with your actual scan and selection, including four intact rows and columns on every side. Omit `--out` to inspect the decision first. Use the [complete instructions](REPRODUCE.md) for input restrictions, controlled experiments and CT rendering. The [per-case measurements](results/holdout.csv) and [crossing table](results/crossings.csv) allow independent reanalysis.

Research prototype prepared with AI assistance. CT and mesh attribution: Vesuvius Challenge, CC BY-NC 4.0, modified for the comparisons. See [data rights and provenance](DATA.md).
