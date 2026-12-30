# Which part of a surface repair helps?

Supplementary comparisons for Papyrus Second Look · 30 December 2026 · [Chart](controls.html) · [Four-direction follow-up](../scanfit/DIRECTIONS.md)

**A correction measured at the rim helped on large enclosed gaps. On open edges the clearest gain came from adding CT information.** Two counterexamples limit the scope: a geometry-only curvature estimate beat the rim fit on small holes, and the uncorrected elastic midpoint with the same CT update was slightly better on open edges.

These are exploratory comparisons on previously scored cases. We used real released traces of [PHerc0139](https://scrollprize.org/data_browser/PHerc0139), [PHerc0172](https://scrollprize.org/data_browser/PHerc0172) and [PHerc1667](https://scrollprize.org/data_browser/PHerc1667). All fits received masked arrays. The hidden trace supplied the reference and its normals for scoring. Average the absolute normal error within each case, then weight each case equally. XYZ is the corresponding Euclidean error. Both are in µm; “>100” counts individual sites over 100 µm in absolute normal error. Held cases remain in the results.

The [direct call to the upstream VC inpainting function](../native/README.md) is a separate experiment on all 540 large openings. Those scores and Ceres diagnostics are kept outside the chart on this page. No desktop UI was used in either comparison.

## 1. Geometry on the original windows

| Method | Inputs beyond the surviving target | 540 large: normal / XYZ | >100 | 180 small: normal / XYZ | >100 |
|---|---|---:|---:|---:|---:|
| Masked thin-plate spline | None | 50.13 / 56.78 | 38,592 | 11.80 / 12.76 | 33 |
| Curvature start | None | 44.68 / 50.76 | 33,435 | **9.14 / 9.96** | 22 |
| Elastic | None | 37.48 / 41.41 | 22,501 | 10.51 / 11.11 | 27 |
| Elastic midpoint | Adjacent pair | 36.13 / 39.99 | 17,935 | 13.98 / 14.58 | 33 |
| 50:50 blend of these two elastic estimates | Adjacent pair | 32.55 / 36.29 | 15,469 | — | — |
| Rim correction | Adjacent pair | **29.48 / 33.26** | 13,648 | 10.42 / 11.02 | 26 |

The strongest tested same-input comparator here is the 50:50 blend on the large openings. It was added after the original benchmark and scored only on those 540 cases. The 3.07 µm reduction over that blend corresponds to 9.4%. On the 7×7 holes the curvature start had lower error in 108/180 cases; it also had the lower mean on each of the three scrolls. The other 180 original cases were one-sided extensions: straight continuation with CT off gave 188.74 µm, compared with 65.91 for rim correction. These have very different inputs.

**What was independently implemented** in [geometry_controls.py](geometry_controls.py) · [all 1,676 measurements](geometry.csv):

- `mask_tps`: solve a 2-D thin-plate radial basis interpolation with an affine term, normalized UV coordinates, a two-site Chebyshev band of valid points and smoothing 0.0001. Maximum observed band size 216, below the cap of 512. We supply the common mask and no clicks. See VC3D [settings](https://github.com/ScrollPrize/villa/blob/521da2e0150349d3cbff46c549b5cec9ed479a37/volume-cartographer/apps/VC3D/segmentation/panels/SegmentationManualAddPanel.cpp#L333-L365), [samples](https://github.com/ScrollPrize/villa/blob/521da2e0150349d3cbff46c549b5cec9ed479a37/volume-cartographer/apps/VC3D/segmentation/tools/ManualAddTool.cpp#L794-L892) and [kernel](https://github.com/ScrollPrize/villa/blob/521da2e0150349d3cbff46c549b5cec9ed479a37/volume-cartographer/apps/VC3D/segmentation/tools/ThinPlateSpline3d.cpp#L16-L96). SciPy solves this system independently of the UI's line selection and OpenCV solver.
- `curvature_start`: the [published geometry step](https://github.com/sa6ag9/villa/blob/c22ee50e18f19332f93a529b36ad3e5343fd3669/scripts/scrollphase-repair/METHOD.md#L5-L13) from Scrollphase Repair, computed from the positive grid Laplacian. Solve the clamped biharmonic system and its higher-order extension with coefficient 0.20, then bound the vector difference smoothly at eight L0 voxels. This omits the entire M7 refinement. We checked the plain biharmonic mean against Second Look’s existing plate on all 720 enclosed original cases (tolerance 0.001 µm).
- `straight_off`: the [initial straight continuation](https://github.com/ScrollPrize/villa/blob/521da2e0150349d3cbff46c549b5cec9ed479a37/volume-cartographer/apps/VC3D/segmentation/tools/ManualAddTool.cpp#L1176-L1235) from a four-row measured strip, with three available backward steps and lateral averaging over ±2 columns. The default Manual Grow tool follows the sheet. Native projection, streamlines, FoldBridge, GrowPatch Inpaint and full Scrollphase were **not run**.

## 2. Follow-up CT controls

Seven additional target windings contributed two 21×21 windows each. Every window supplied one 13×13 interior omission and two 8×21 one-sided extensions. The tasks overlap. There are 14 windows on three familiar scrolls; the 42 rows of cases do not support inference as independent observations. PHerc1667 contributes one target, uses stride three and CT level 2. The other two use stride one and level 0.

| Estimator | 14 interiors: normal / XYZ | >100 | 28 edges: normal / XYZ | >100 |
|---|---:|---:|---:|---:|
| Elastic midpoint | 15.68 / 16.45 | 0 | 50.05 / 56.13 | 572 |
| Rim correction | 13.25 / 14.04 | 0 | 51.39 / 57.24 | 525 |
| Rim + original CT update | 11.90 / 12.76 | 0 | 43.76 / 49.86 | 444 |
| Rim + discrete CT shifts | **11.73 / 12.60** | 0 | 44.04 / 50.11 | 450 |
| Midpoint + CT, common support | 12.45 / 13.32 | 0 | **43.28 / 49.46** | 437 |
| Rim + CT, common support | 11.90 / 12.76 | 0 | 43.76 / 49.86 | 444 |

**The original CT update versus its own starting surface.** It reduced mean normal error in 9/14 interiors and 27/28 extensions. All seven per-winding means improved for edges. The number of extensions with a guide intersection fell from 14 to 11, while the number of affected quads with a guide intersection **rose from 154 to 184** out of 4,480. Interior crossings went from 44 to 68 quads in one case. Checks allowed 12 interiors and 14 edges to proceed to human review. Four of the latter still had a >100 µm error. These scores cannot certify layer identity, ink quality or safety.

**Does the derivative-based update itself matter?** [ct_controls.py](ct_controls.py) · [measurements](ct.csv). Keep the 8× sampling, ±6-voxel raw CT profiles, evidence weights, smoothness, magnitude prior, clamping and half step. Replace only the differential shift estimator with symmetric weighted squared differences (SSD) at five lags, −2 through +2, on the central nine samples. Interpolate around a unique interior minimum with a parabola. This is an independent narrow-band control. It shares the idea of neighboring profile alignment with [Scrollphase](https://github.com/ScrollPrize/villa/pull/3135), whose full fitter uses M7 and a much broader search. On interiors SSD won 10/14 comparisons; on edges the original update won 17/28. These data support local CT alignment, with mixed evidence about which estimator to use.

**Does rim correction still help after CT?** [common_support.py](common_support.py) · [paired measurements](common.csv). Both estimators use the same guides and the same fixed CT refinement at their own proposed surfaces. The midpoint needed one unrecorded CT chunk on each of `PHerc0172_w059_001_top` and `PHerc0172_w083_000_bottom`. The unmodified comparison records both as missing. On the 26 complete edges, the midpoint scored 43.05 µm and the rim 45.44 µm. The two missing cases had unusually strong rim results, so that subset is a poor summary of all 28.

For a sensitivity check on **all 28**, remove a ray from both fits whenever any of its 13 depths lacks an interpolation corner on either side. In the two cases this removed 11 and 7 of 14,329 rays respectively and 25 and 15 of 20,544 relevant edges. Recompute the weight scale on the remaining edges. No missing scan value was replaced. The original rim solve on unrestricted rays was verified before restricting it. Common-support mean error was 43.2785 µm for the midpoint and 43.7604 µm for the rim. The rim won 12, tied two and lost 14; eight midpoint proposals and eleven rim proposals crossed guides. Interiors favored the rim by 0.55 µm. These alternate estimates only test the mechanism. No decision rule was relaxed and no repair was exported.

## Reproduction

Python 3.12.13, NumPy 2.4.6, SciPy 1.17.1, tifffile 2026.3.3, one CPU thread. Supply the original Second Look `repair` source, `scanfit` follow-up source, their result tables and prepopulated caches. The following commands use placeholders for those directories and a fresh output directory. All four scripts are offline. The chart and summary alone need only the result tables. Output paths must be new.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -B geometry_controls.py --repair REPAIR --scanfit SCANFIT --cache MESH_CACHE --fresh-cache FRESH_CACHE --out OUT/geometry.csv
python -B ct_controls.py --repair REPAIR --scanfit SCANFIT --fresh-cache FRESH_CACHE --out OUT/ct.csv
python -B common_support.py --repair REPAIR --scanfit SCANFIT --fresh-cache FRESH_CACHE --ct OUT/ct.csv --out OUT/common.csv
python -B compare.py --repair REPAIR --scanfit SCANFIT --measurements OUT --out OUT/controls.html
```

Input table fingerprints (SHA-256):

| Table | Digest |
|---|---|
| `repair/results/holdout.csv` | `783d2de5c5430dac1b8551329ec0f07589a57e39a47a60283c3959275cada853` |
| `repair/results/blend.csv` | `a397182d348a151a4ef415f4c0ea864775ecbc9692464154cf49b0b17ae0a80f` |
| `scanfit/fresh.csv` | `a1bc30a4a6d98145f2e544f95857a7c609e39cc85ccc99850c66dffc86266b04` |

The scripts check the project’s mesh and CT digests for data they read. The geometry script also checks whether the native projection walk could start: the 24 L0 panels require 343 distinct 128³ chunks just for the initial edge normals, 132 absent in the follow-up cache and 124 absent even after combining both caches (260,046,848 raw bytes). No mid-step or later queries are included in this lower bound on missing local coverage. The four remaining panels have only L2 CT. An actual comparison requires matched L0 coverage and the native program; extrapolating these scores to that workflow would be misleading.

## Credit and licence

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge. [Source and citation](https://scrollprize.org/data#how-to-cite) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The data-derived chart and measurements retain the noncommercial data licence. Changes: masking measured coordinates, interpolation, estimating positions, CT resampling and numerical comparisons. For historical trace provenance see [EduceLab-Scrolls, Parsons et al. (2023)](https://doi.org/10.48550/arXiv.2304.02084), EduceLab/The University of Kentucky. The original software is [MIT licensed](../LICENSE). AI coding assistance was used. This independent study implies no endorsement.
