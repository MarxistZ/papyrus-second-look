# Independent replay of the four-direction test

**30 December 2026 · offline.** All **324 [score rows](../scanfit/directions/scores.csv)** matched, including 162 CT updates and 108 review decisions. Counts, reasons, flags and blanks agreed exactly; numeric differences were below 5 × 10⁻⁹. The [replay](direction_audit.py) shares the locked geometric optimizer and convergence flags. [Separate routines](numerics.py) recompute CT profiles, corrections, errors and vetoes. All starts converged. Float32 rounding put 37 applied maxima above the nominal 2.5-voxel bound (largest 2.50051).

## Masking and scan reuse

- Summed-area selection reproduced all 54 [disjoint frames](../scanfit/DIRECTIONS.md), including collars. Relative to the 21 × 21 origin, bottom, top, right and left map `(u,v)` to `(9+u,v)`, `(11-u,v)`, `(v,9+u)` and `(v,11-u)`. Only `u=0…3` is observed. XYZ stays fixed. Top and left swap local AC and BD relative to the original chart.
- Fresh arrays hid 8,442 sites at `(-1,-1,-1)`. All anchors survived bitwise. Guide-free fits reproduced every `elastic` start exactly. No target coordinates repeated within specimen. No hidden vertex exactly matched a guide vertex; **59** were within one native voxel (minimum **5.48 µm**).
- Within each specimen, no winding, mesh key or mesh digest recurred from the original repair or seven-triplet studies. The separate [coverage experiment](../coverage/samples.json) used the PHerc0172 w062 segment on another reconstruction. Shared tracing history remains possible.
- All 108 mesh files and 1,097 CT blocks matched their digests (2,417,574,030 bytes). Predictions alone reproduced the block plan. Marking eight interpolation corners at 13 depths, including collars, gave 83,169,379 distinct voxels in 1,029 blocks; 44,902,185 occurred in all three starts within their respective windows.
- **Zero profile voxels** recurred between windows or with earlier profile fits. PHerc0172 w086 strip and w089 left sampled two common blocks. The w077 square and earlier w080 screen square sampled three common blocks. The seven-triplet cache shared no CT keys. Prior visual inspection cannot be ruled out.

## Failure modes

**Sparse fill was sampled.** PHerc0172 has four all-zero blocks at ZYX `{74,75} × {26,27} × {56}`. Only `w077_000_bottom` touched fill: 66,718 voxels in three blocks; `75/27/56` was margin only. Of 773 elastic, 558 midpoint and 515 guided rays touching fill, none passed smoothed support. All three updates ran and worsened mean normal error (guided: 94.76 → 101.96 µm). Across all starts, 23,711 of 2,947,266 rays contained raw zeros; 9,140 incident edges passed support despite a raw zero. Zeros alone cannot identify sparse fill. Remote absence cannot be reverified offline.

**Guide conflicts.** In the [paired results](../scanfit/directions/README.md), edge mean absolute normal error fell from 40.33 to 35.89 µm. Crossed quads rose from 532 to 550 while affected cases fell from 17 to 14. Midpoint + CT had 260 crossed quads at 45.78 µm. The withheld traces themselves crossed guides: 1,021 quads in 13 edges and 315 in four interiors. All 32 guided and 32 flow triangle reversals occurred on `PHerc0172_w077_001_top`; its reference had three against its own averaged normals.

**Stretched guides.** On PHerc0172 w078, **2,787 of 351,519** intact quads exceeded twice the nominal step in corner-to-centroid radius. None of their boxes overlapped any affected w077 estimate or reference region. The [natural-gap survey's](../scanfit/natural.py) 500-face limit is separate. The replay tested all intact guide boxes and strict triangle piercings under both diagonal choices, excluding grazing, coplanarity and self-intersections.

| Local decision | Pass | Weak support only | Possible crossing only | Both | Triangle veto only |
|---|---:|---:|---:|---:|---:|
| Edges, guided | 19 | 3 | 1 | 12 | 1 |
| Edges, flow | 20 | 5 | 1 | 10 | 0 |
| Interiors, guided | 14 | 0 | 0 | 4 | 0 |
| Interiors, flow | 14 | 1 | 0 | 3 | 0 |

The table counts recorded reasons. A triangle veto is listed only when other local checks passed. `PHerc0139_w058_000_bottom` passed after CT but retained its original veto. Four of 19 eligible edges still had 95 sites over 100 µm; **58** were in `PHerc0172_w062_002_right` (peak **417.90 µm**). One of 14 eligible interiors, the w062 square, had seven such sites. Controls had no review decision. These checks cannot certify winding identity or safe export.

## Reproduce

Use the [pinned environment](README.md#reproduction-and-scope) and three populated caches. From the repository root:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -B evidence/direction_audit.py --old-cache ORIGINAL --cache SEVEN_TRIPLETS --directions-cache FOUR_DIRECTIONS
```

The script reads local files and prints diagnostics. Numeric tolerance: 10⁻⁷ absolute. Score SHA-256: `57167f718aa11841a8c096fe7d4d11e80cf966532a484a9b8c0d8cc9bf5123ec`.

**Rights.** Original code: [MIT](../LICENSE). Derived results: Giorgio Angelotti et al., *Vesuvius Challenge – CT Scans of Herculaneum Papyri*, Vesuvius Challenge. [Full credit](../repair/DATA.md#attribution-and-conditions) · [Source](https://scrollprize.org/data) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Changes: masking, interpolation, fitting and numerical comparison for noncommercial research. AI coding assistance was used.
