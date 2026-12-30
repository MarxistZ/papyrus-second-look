# Can local CT improve a geometric proposal?

One optional step aligns neighbouring CT profiles after a geometric fit. The strongest evidence here is for **short extensions with a known edge and two neighbouring turns**. Their mean normal error fell in both follow-ups, including all four directions in the second. The number of guide-crossing quads rose in both edge tests. The new fit is a proposal for a tracer to inspect.

[Run the 49 MB example](../USAGE.md#repeat-the-ct-edge-example) · [Six paired CT views](PLATES.md) · [All four directions](directions/README.md) · [Real missing edges](NATURAL.md) · [Independent replay](../evidence/README.md)

## What the scan contributes

The original [geometric study](../repair/METHOD.md) used CT only to score and illustrate results. Here we use CT as an **input**. The reference is a released trace concealed before fitting. These windows come from familiar specimens with additional, disjoint target/guide files within the repair studies. Adjacent traces can share ancestry, and traces can already intersect. They do not establish physical truth.

| Follow-up | Task | Cases | Geometry → with CT, normal µm | XYZ µm | Sites above 100 µm | Crossed quads | Lower mean error | Review |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Seven triplets | One edge | 28 | 51.39 → 43.76 | 57.24 → 49.86 | 525 → 444 | 154 → 184 | 27 | 14 |
| Seven triplets | Interior | 14 | 13.25 → 11.90 | 14.04 → 12.76 | 0 → 0 | 44 → 68 | 9 | 12 |
| Nine more triplets | One edge | 36 | 40.33 → 35.89 | 47.85 → 43.54 | 590 → 522 | 532 → 550 | 29 | 19 |
| Nine more triplets | Interior | 18 | 12.92 → 10.29 | 13.68 → 11.17 | 11 → 8 | 191 → 187 | 15 | 14 |

Each mean weights cases equally, including holds. Normal error is absolute displacement along the hidden trace's normal. XYZ is Euclidean distance. Crossed quads count touched cells with a strict triangle intersection against either guide under at least one choice of diagonals. Review requires clearance at both stages under the study's guide-based rules. The subsequent same-chart check on actual missing regions is separate.

- **First follow-up.** [Plan](FRESH.md), [locations](windows.json), [results](fresh.csv). Each of 14 windows provided two edges with shared anchors and an overlapping interior task. Among the 14 reviewable edges, four still have at least one discrepancy above 100 µm. [One contains 80 such sites out of 168](plates/PHerc0172_w071_001_top.png). Three locally passing CT fits retain the original veto.
- **Four directions.** [Plan](DIRECTIONS.md), [locations](directions/windows.json), [results](directions/scores.csv). Here all 54 source windows are disjoint, six per triplet. The CT update lowered the four-edge mean on all nine targets, from 34.51 to 27.56 µm on PHerc0139 and 42.00 to 38.28 µm on PHerc0172. It lost on seven individual edges. Of 19 reviewable edges, four still exceed 100 µm at a total of 95 sites. On w062 right, 58 sites exceed that threshold. [Breakdown by direction, shape, specimen and turn](directions/README.md).
- **Matched CT access.** On the 36 edges, applying the same CT step to the elastic midpoint scored 45.78 µm, compared with 35.89 for the rim fit. It also crossed substantially fewer quads: 260 versus 550. In the first study an exploratory comparison on [common available rays](../controls/README.md) went the other way: 43.28 µm for the midpoint with CT, 43.76 for the rim with CT. A discrete shift control also won on the first interiors. The advantage of a particular initialization or profile estimator depends on the sample. Do not pool these studies.

![Each first-cohort window, including holds, and the change in mean normal error](plates/index.png)

## The half-step

1. Start from the float32 [rim-corrected fit](../repair/solver.py). Sample a bicubic chart at eight subdivisions per site interval. Follow the local normal at each fine point through 13 trilinear CT samples, offsets −6 to +6 in scan-level voxels. L0 is native for PHerc0139 and PHerc0172. PHerc1667 uses L2, with native XYZ divided by four.
2. Smooth each profile along depth (Gaussian σ = 0.85). On each fine-grid edge, take the profile difference `δ` and the centred depth derivative `g` of the average profile. On the central 11 depths, accumulate `w = Σ a g²` and `b = −Σ a g δ`, using Gaussian weights `a` with σ = 2.65. A pair is unsupported if any smoothed sample is at most 0.5. If fewer than 30% of edges touching an unknown have `w > 1`, return the original coordinates unchanged.
3. Bilinearly interpolate a scalar shift per hidden vertex and difference it along each fine edge to get `A u`. Observed shifts are fixed at zero. The normal equations use `Aᵀ diag(w r) A` and `Aᵀ (b r)`, with `r = 1 / max(1, mean(w), 0.25 w)` and the mean taken over edges touching unknowns. Add 0.005 times the identity and 0.15 times the discrete plate stiffness. Reject a relative residual above 10⁻⁷.
4. Take `5 tanh(u/5)` along the normal in scan voxels. Round this full candidate to float32, then interpolate halfway toward it at missing sites only. The nominal maximum is 2.5 scan voxels. Float32 rounding can put it slightly above 2.5; the code checks 2.51. `max_shift` describes the full step, `actual_max_voxels` the applied step. See [profile_flow.py](profile_flow.py) and [local_ct.py](local_ct.py).

The research scripts score every predicted surface, including estimates withheld from export. The [user command](../inspect_gap.py) stops before reading any CT block when geometry is held. It independently tests the shifted result, retains every original veto and excludes these proposals from the earlier priority model. A requested CT fit with insufficient signal or zero measurable movement is held. This distinction matters in the [follow-up with real absent sites](REAL_EXTRA.md).

The [first screen](PLAN.md) used previously inspected locations, including a fully masked square and a supplementary square on w038 where the initial full step increased error. The [15 settings](sensitivity.csv) varied magnitude, bending and step fraction. The selected half-step had the lowest mean across the 12 development squares. It was used unchanged in both follow-ups. The local plans have no independent timestamp. Related profile methods include [Scrollphase Repair](https://github.com/ScrollPrize/villa/pull/3135) and [Recto local solvers](https://github.com/nestorvfx/RectoLocalScrollSolvers); the [comparators](../controls/README.md) specify which computations were actually run.

## Reproduce from the repository root

Use [the pinned Python environment](../repair/REPRODUCE.md#environment). The original geometry cache, first follow-up and four-direction test each have their own file inventory and budget. **Use separate directories.** Only `--fetch` enables transfers in the commands below. Keep the output files separate too.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -B scanfit/fresh_data.py --cache fresh-cache --phase mesh --fetch
python -B scanfit/fresh_data.py --cache fresh-cache --phase scan --fetch
python -B scanfit/fresh_test.py --cache fresh-cache --out repeat-first.csv
python -B scanfit/plates.py --cache fresh-cache --check scanfit/plates
python -B scanfit/check_directions.py --cache directions-cache --fetch --out repeat-four.csv
python -B scanfit/direction_report.py --scores repeat-four.csv --out repeat-four.md
```

The first follow-up contains 84 chart files and 372 CT blocks (972,866,609 bytes). The four-direction comparison contains 108 chart files and 1,097 CT blocks (2,417,574,030 bytes). The latter takes the union of blocks around **all three starts**, then applies the same update at each predicted position. With no caches at all, `python scanfit/direction_report.py` validates and regenerates the published tables in memory. For the first screen, first fill the [original CT cache](../repair/REPRODUCE.md#3-fixed-ct-comparisons) and then run:

```sh
python -B scanfit/evaluate.py --cache cache --out repeat-screen.csv
python -B scanfit/sensitivity.py --cache cache --out repeat-settings.csv
python -B evidence/tables.py --repair repair --study scanfit --old-cache cache --cache fresh-cache
python -B evidence/replay.py --repair repair --study scanfit --old-cache cache --cache fresh-cache
python -B evidence/direction_audit.py --old-cache cache --cache fresh-cache --directions-cache directions-cache
```

The releases include [mesh](mesh-sha256.json) and [CT](scan-sha256.json) digests, as well as [second-test mesh](directions/mesh-sha256.json) and [CT](directions/scan-sha256.json) digests. The [independent CT and decision replay](../evidence/DIRECTION_AUDIT.md) shared the geometric optimizer. No trilinear interpolation corner overlapped another window or an earlier CT profile experiment in the second test. A separate voxel-coverage fixture used the same w062 segment on another registration.

**Execution notes.** The four-direction transfer initially stopped at a 404. Four PHerc0172 L0 keys at `{74,75}/{26,27}/56` were absent in the public bucket. Each was checked by HTTP status, exact object listing and [level metadata](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0172/volumes/20241024131839-7.910um-53keV-masked.zarr/0/.zarray) with zero fill. Only this pinned acquisition path and the original PHerc1667 rule support confirmed sparse blocks. The w077 bottom case sampled three of these blocks. Rays touching fill failed support, yet all three updates worsened the mean. A local missing file always stops the reader. The initial guide index also stopped on w078 with 2,787 stretched faces. We batched their bounding-box checks with the same triangle predicate. All faces were retained. No window was replaced.

**Data and rights.** CT scans and charts: Giorgio Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, Vesuvius Challenge. [Full attribution, registration and ancestry](../repair/DATA.md) · [Source](https://scrollprize.org/data) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Changes include sampling, masking, fitting, cropping, contrast adjustment, overlays and measurement. Original code and documentation: [MIT](../LICENSE). AI assistants contributed to design, implementation, testing and writing.
