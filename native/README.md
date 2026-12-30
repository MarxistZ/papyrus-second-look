# Direct comparison with VC inpainting

This follow-up runs the **upstream C++ hole-filling kernel** on exactly the large interior windows in the [geometry experiment](../repair/PROTOCOL.md). It tests a single function on float32 point grids. Desktop import, editor behavior, full-chart processing and interactive repair are outside its scope.

[Paired results and all 12 CT views](results/summary.md) · [540 individual cases](results/cases.csv) · [CT scores](results/ct.csv) · [Build and stream fingerprints](results/run.json)

The kernel filled all **246,060 sites** in 540 holes. Mean absolute error along the concealed mesh normal was **65.75 µm** for the direct call, **65.39 µm** for the older loss approximation and **29.48 µm** for the method with two flanking windings. The guided method beat the direct kernel in 518 holes and lost in 22. The two VC scores differed by more than 10 µm on 83 holes despite their similar averages.

**Solver limits matter.** A byte-identical diagnostic replay reported Ceres convergence on 435 cases. The other 105 reached the 2,000-iteration limit with a usable iterate. All 540 count. Among the 435 converged cases, the kernel and the guided method averaged 60.58 and 26.20 µm respectively.

![First scheduled square, showing the reference, plain Ceres kernel, loss approximation and guided repair with their fixed-Z sections](results/figures/PHerc0139_w026_000_square.png)

*PHerc0139 w026, first scheduled square. The original plan included one square on each of 12 targets. On the 11 with reference CT signal the direct kernel's mean render correlation was 0.2571, versus 0.2597 for the approximation and 0.5621 for the guided method. [PHerc1667 w038](results/figures/PHerc1667_w038_000_square.png) has no signal and remains in the figure set.*

## What ran

The tested revision is [ScrollPrize/villa `4d992c060f542cb752879f5185bbf6e938a22e83`](https://github.com/ScrollPrize/villa/tree/4d992c060f542cb752879f5185bbf6e938a22e83/volume-cartographer/core). Both files are fetched by commit and checked byte for byte before compilation:

| Upstream file, relative to `volume-cartographer/core` | SHA-256 |
|:--|:--|
| [src/InpaintSurface.cpp](https://github.com/ScrollPrize/villa/blob/4d992c060f542cb752879f5185bbf6e938a22e83/volume-cartographer/core/src/InpaintSurface.cpp) | `098cc3f740eb9da327713fb226d2ed8e5c61ebf0100f875e3db165b587b7e376` |
| [include/vc/core/util/InpaintSurface.hpp](https://github.com/ScrollPrize/villa/blob/4d992c060f542cb752879f5185bbf6e938a22e83/volume-cartographer/core/include/vc/core/util/InpaintSurface.hpp) | `cd3e9812d0858eb04b46f1b2bbcb4a02f0a917bad30994c12c24695253dcc008` |

`villa` means the one-argument call `vc::core::util::inpaintSurfaceHoles(points)` in [bridge.cpp](bridge.cpp). The unmodified header supplies **unit = 0.0, max_iters = 2000**. For each surrounded eight-connected component, the kernel takes a two-node enlargement of the bounding box and estimates spacing from known four-neighbor distances there (upper median for even counts). It initializes by diffusion and harmonic relaxation, then calls Ceres with `SPARSE_NORMAL_CHOLESKY`. The bridge supplies the original level-zero voxel coordinates directly, with no normalization, prefill or manual spacing override.

`vc` is the existing [Python approximation](../repair/baselines.py) using L-BFGS-B with the benchmark's 5,000-iteration limit, a different harmonic solver and different stopping rules. `guided` uses two adjacent windings and the measured boundary. Both controls use the scores in the [original holdout](../repair/results/holdout.csv). `villa` and `vc` see only the masked target; the guided method has additional information. The separate [native-pitch experiment](../repair/native.py) on PHerc1667 uses different sites.

## Masking and scoring

1. [compare.py](compare.py) checks the protocol files, holdout and public object hashes. It calls the original `load_triplet` and `sample` for all 75 windows on each of 12 held-out turns. All 900 case IDs, shapes, scrolls, turns, rows, columns, strides and masked counts must agree with every corresponding release row. Whole windows including their collars must be disjoint within a turn.
2. Keep 15 squares, 15 strips and 15 oblique holes per target, retaining their original indices. The respective frame sizes are 31 × 31, 19 × 39 and 33 × 33, with 529, 341 and 497 sites concealed. Coordinates are zero-based in the evaluation grid; multiply by stride for the source chart. PHerc1667 retains every third row and column from index zero. Nominal steps in µm are 187.24, 158.20 and 143.94 for PHerc0139, PHerc0172 and PHerc1667.
3. Each input frame is two little-endian uint32 dimensions followed by row-major float32 XYZ, with every hidden triplet replaced by `(-1,-1,-1)`. The frozen input hash covers **only** these frames. The disconnected container receives that stream on stdin. Its sole read-only bind mount holds just build inputs. It has no mesh cache, CT, guides, reference coordinates, scores or case metadata. Each output frame is an int32 filled count followed by the complete float32 grid. Frame hashes include the respective header.
4. The scorer rebuilds the cases outside the container, rechecks every masked byte and tests output counts, finite valid positions and exact anchor bits before calling the original [benchmark.scores](../repair/benchmark.py). `status` describes these output checks. `voxel_um` converts level-zero XYZ to µm; `step_vox` is the nominal evaluation step; `roi_unit_vox` independently computes the default spacing from the visible ROI for inspection. `short` and `long` divide touched edge lengths by the nominal step. The reference is a released trace, with possible errors and shared ancestry between windings.
5. The ordinary API discards the Ceres summary. A **separate** [diagnostic replay](audit.cpp) uses GNU ld wrapping, forwards the same arguments to the real solver and records the summary after return. The primary executable has no wrapper. [run.sh](run.sh) requires byte equality of both complete result streams before emitting diagnostics. `termination`, `usable`, `last_iteration`, initial and final costs, parameter count and solver settings come from that replay. A usable output can reach the iteration limit. Every measured case stays in the comparison.

## CT evidence

[views.py](views.py) handles the planned index-000 square on each target after fitting. The displays use the same contrast within each row, a nominal 1 mm surface bar and the same reference-selected fixed-Z XY plane for every column. Geometry uses the full XYZ resolution; CT is L0 for PHerc0139 and PHerc0172, L2 for PHerc1667. Surface views average offsets −3, 0 and +3 along each surface's normal. Scoring uses offsets −6, −3, 0, +3 and +6 in the selected CT level, before display contrast or resizing. Pearson correlation (NCC) is unitless; MAE is in **raw 8-bit intensity levels (0–255)**. A nonzero-reference sensitivity column is also recorded.

The scorer verifies every required chunk against the release hashes and checks section Z, pyramid factor, hidden UV pixel count and reference support against [ct_test.csv](../repair/results/ct_test.csv). A blank reference keeps its figure and geometry but has empty CT score fields. These tests measure agreement with an existing mesh and its render. They cannot establish sheet identity, accurate ink recovery or readable text.

## Reproduce

Use Python 3.12 with the [repair requirements](../repair/requirements.txt) and the adjacent `repair/` directory (or set `WRAPFILL_REPAIR` to its location). Run from this directory. The table checks need neither Docker nor the data cache:

```sh
python tests.py
python report.py --check
```

For the full run, prepare the public test meshes and, for `--ct`, the scheduled test CT cache as in [repair reproduction, steps 2 and 3](../repair/REPRODUCE.md). Default cache: `../repair/cache`; supply `--cache` to both `compare.py` commands and the `tests.py --streams` check for another location. No online fallback occurs during scoring. Use a fresh working directory for outputs:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir rerun
python compare.py prepare --masked rerun/masked.bin
sh run.sh rerun/masked.bin rerun/predictions.bin rerun/audit.log
python compare.py score --masked rerun/masked.bin --predictions rerun/predictions.bin \
  --audit rerun/audit.log --out rerun/results --ct --recheck
python tests.py --streams rerun/masked.bin rerun/predictions.bin --table rerun/results/cases.csv
python report.py rerun/results
python report.py rerun/results --check
```

The stream test takes the original CSV origins back to full-resolution XYZ grids, applies stride directly, checks each input and output digest, then independently calculates normal and Euclidean errors with central differences. It bypasses `sample()` and `benchmark.scores()`. All 540 frames passed. We also refitted both controls on all windows: scores at the eight-decimal release precision, iteration counts and success flags matched for 540/540 `vc` and 540/540 `guided` fits.

Omit `--ct` for geometry only. `--recheck` independently refits both controls using `benchmark.compare` on all 540 cases. Without it, only the illustrated controls are refitted. Checks allow 0.01 µm for control mean normal, mean XYZ and p95 errors, 0.0005 for NCC and 0.02 intensity levels for MAE. To run just the plain kernel once, omit the third argument to `run.sh` and both `--audit` and its path when scoring. In that mode no Ceres termination claim is possible.

The scripts use Docker, `curl`, `cmp` and `sha256sum` or `shasum`. The reference build used Linux arm64, GCC 12, Ceres 2.1, OpenCV 4.6 and SuiteSparse 5.12. Budget roughly 95 minutes on one CPU per full C++ pass on comparable hardware. `run.sh` runs the optional replay sequentially.

[dependencies.sh](dependencies.sh) uses Debian's signed Bookworm repositories, with a non-root download-only APT process and no project mounts. The package archives totaled 122 MB, in addition to the base image and package indexes. [offline.sh](offline.sh) unpacks them into temporary memory, verifies the two source digests, builds and runs as a non-root user without networking. APT security updates can change package versions; compare the recorded package-set fingerprint. Numerical results may vary across architectures or library releases.

For a real-kernel smoke test without chart data, use these commands. This incurs a separate dependency download. Two flat grids have a 25-site interior hole; the second also has one disconnected border sentinel which must remain unfilled.

```sh
python tests.py --smoke-input smoke.in
sh run.sh smoke.in smoke.out
python tests.py --smoke-output smoke.out
```

## Credits

Original adapter and analysis code: MIT, under the project software license. Upstream source, libraries, compiled executables and raw grids are excluded. The measured results and modified CT/mesh views are attributed to the **Vesuvius Challenge and its scanning and segmentation contributors**, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Modifications include masking, reconstruction, resampling, contrast adjustment and annotation. See [data sources, full citation and terms](../repair/DATA.md). No endorsement is implied.
