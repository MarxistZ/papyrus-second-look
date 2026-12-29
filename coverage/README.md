# Voxel coverage for bicubic papyrus surfaces

This is a local research prototype for the [Vesuvius Challenge](https://scrollprize.org/prizes#progress-prizes). It converts a single TIFXYZ surface into a sparse three-dimensional binary mask and a separate uncertainty mask. A positive voxel has a point on the interpolated sheet inside it. The method can retain thin corner intersections missed by uniform sampling.

The experiments measure the geometry of published **meshes**. They do not establish that the interpolated sheet coincides with the true recto everywhere. This coverage module does not train a model, detect ink or evaluate a reading. AI coding assistants prepared the implementation and documentation.

## Reproduction

Tested on macOS arm64 with Apple Clang 21, Python 3.13.13 and the already installed Pillow 12.3.0. A little-endian machine, C++20 compiler with `__int128` and Python with Pillow are required. For another compiler, pass `CXX=clang++` or `CXX=g++` to `make`. There is no dependency on the organizer's binaries, scripts, models, cloud account or submission API.

From this directory:

```sh
make
make test
make sanitize
make fetch
python3 -B check_witness.py
make verify
```

`make fetch` fetches the four pinned meshes (16 objects, about 7.9 MB) from the [public S3 bucket](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/index.html). Existing objects are checked against their SHA-256 digests. The base test requires no CT volume. `make verify` repeats the 12 comparisons and checks the counts and sampled witnesses against [evidence.json](evidence.json). To regenerate the local results and comparison image, use `python3 -B experiment.py --write`. The coarse and native tests overlap in physical area; avoid summing them as independent observations.

`make bundle` recreates and tests a local archive with sources, references, experiment results and the comparison image. It excludes raw data and binaries. No upload is performed.

Example: write a small native-resolution region with a uniform reference to a **new** output directory:

```sh
python3 -B voxelize.py --sample PHerc0211 --window 142 35 158 51 \
  --depth 28 --compare 4 --output .build/region.zarr
```

Count the complete PHerc. 211 mesh without exporting the volume:

```sh
python3 -B voxelize.py --sample PHerc0211 --depth 28 --compare 4
```

For a local TIFXYZ directory, replace `--sample PHerc0211` with `--mesh PATH --shape Z Y X --micrometers PITCH`, using native scan dimensions and isotropic voxel pitch. `--window U0 V0 U1 V1` selects a half-open rectangle of stored-grid **cells** (column first). Derivatives use the original mesh outside the window. `--level L` divides XYZ by `2^L` and rounds the output shape up; it creates a new label grid with origin zero. `--compare 4` adds a mathematical quarter-voxel reference; omit it for production. `--local-reference` sets that reference's grid spacing from the selected window. It leaves the adaptive method unchanged.

### Output and interpretation

- `0/` is a sparse Zarr v2 uint8 array (ZYX, 32³ chunks, zlib); its root has NGFF 0.4 multiscales axes and scale metadata. `1` means witnessed. `0` means lacking a witness. A single input mesh does not label other sheets.
- `uncertain/0/` holds any remaining possible intersections with no witness. Use these as unknowns or combine them with the main mask for an upper envelope. If there are no uncertain voxels, the two bounds coincide for the stated geometric model.
- `uniform/0/` is the optional reference mask. `report.json` records the counts and sparse examples. Without a reference, `witness_only` is the full hit count.
- `examples` stores up to 32 repeatably selected `[column,row,uNumerator,vNumerator,denominator,X,Y,Z]` records per case. The point lies at local parameters `(uNumerator/denominator, vNumerator/denominator)` in the named cell. [check_witness.py](check_witness.py) independently evaluates those points with explicit Hermite polynomials and Python `Fraction`, including masked boundaries. It checks each listed positive point, not the global absence of other intersections.

## Data and results

For the complete published PHerc. 211 segment `20261028201525-crop1711-lines123-v9` (native pitch 9.362 µm; 300 × 86 stored vertices), the uniform rule gives 107 × 122 subdivisions per cell. The adaptive result contains every one of the 11,726,282 uniform positives and **673,653 further witnessed voxels**. There are 12,399,935 positives and zero unresolved voxels. In a repeat on this machine with the uniform baseline disabled, the same adaptive count and axial metric were obtained. This is one published segment of the scroll.

“Axial diagonals” counts 2×2 windows in an XY slice whose only two positives are opposite corners, summed over all Z slices. A four-connected traversal cannot move directly between those pixels. Other routes may exist, and genuine geometry can produce diagonal contacts. This diagnostic cannot determine the number of actual tears or a model's accuracy.

| Full segment | XYZ divisor | Uniform | Witnessed | Additional | Axial diagonals: uniform → witnessed |
|---|---:|---:|---:|---:|---:|
| PHerc. 211 | 1 | 11,726,282 | 12,399,935 | 673,653 | 59,319 → 172 |
| PHerc. 211 | 8 | 184,421 | 194,490 | 10,069 | 7,090 → 5,636 |
| PHerc. 139 | 8 | 888,312 | 910,482 | 22,170 | 6,892 → 6,575 |
| PHerc. 172 | 8 | 3,338,189 | 3,489,163 | 150,974 | 5,059 → 4 |

On each of four meshes we also tested the central 4×4 cells at native pitch with global reference spacing. Additional hits were 358 (211), 130 (139), 494 (172) and 33 (Paris 4). In Paris 4 the longest valid edge exceeds 580 voxels, leading to 2,283 × 2,332 reference subdivisions per cell. We restricted the reference test to that window rather than attempting hundreds of billions of global queries.

The figure uses a separate comparison: central 16×16 cells at native pitch, with the reference spacing set by each **window**. Across these four windows the uniform and adaptive counts were 515,686 and 556,325 respectively. For each image we selected the uniform diagonal closest to the central stored vertex, so the zoom illustrates the failure mode. Captions count the whole window. All 12 tests had zero remaining uncertain voxels and zero uniform-only voxels. The 384 example witnesses were independently checked. Six test cases also passed under AddressSanitizer and UndefinedBehaviorSanitizer. The export test re-read raw Zarr chunks and checked their coordinates; no external NGFF viewer or organizer tool was run. On the PHerc. 211 central window, the union of four separately computed 8×8-cell masks matched the single 16×16-cell mask exactly (139,320 positives).

![Axial mask comparison on four real published meshes](axial.png)

## Comparison to vc_reader on real scans

The optional follow-up builds [a small driver](upstream_probe.cpp) around the unmodified `vcr::grid::point` and `Derivatives` C++ headers in [villa at 4d992c0](https://github.com/ScrollPrize/villa/tree/4d992c060f542cb752879f5185bbf6e938a22e83/vc_reader/src/cpp/grid). It uses the same coordinates and step counts as our mathematical reference, constructing the float32 query grid at its original origin. Only the upstream interpolation and derivative kernels are run. This is a single-surface harness with its own TIFF I/O and output mask, outside the Python front end, compiled with fused floating point contraction disabled.

**Whole PHerc. 211 segment:** the kernel run made 286,630,316 valid queries and marked 11,726,295 unique voxels. The adaptive mask had **673,641 positions absent from that mask**, and one float32-only voxel at XYZ (3403, 3975, 9169). Retain this exception: the entire floating-point output is not a subset. The exact uniform and upstream masks differ by 2,895 exact-only and 2,908 float-only positions. See the [machine-readable results](ct_evidence.json).

**Local check:** for each mesh we used grid columns at 1/4, 1/2 and 3/4 of stored width, at half the height (3/4 height for Paris 4, to omit the highest third of Z). Each measurement uses a 16 × 16 cell window and the native 128³ CT chunk containing its central vertex. We use the window's longest edges for the sampling rate, keeping the derivatives of the original chart. Every window reached zero unresolved candidates. Compare only against this particular interpolated window; other chart regions and other sheets are unlabelled. No CT intensities enter the estimates or ranking.

| Across 12 cubes | Positives | Intersections omitted | Outside the model | Missed on a four-connected walk |
|---|---:|---:|---:|---:|
| Upstream kernels, quarter-voxel samples | 285,726 | 18,354 | 0 | 28,831 |
| Bridge each axial diagonal | 287,745 | 16,911 | 576 | 0 |
| One face-connected dilation | 670,415 | 0 | 366,335 | 0 |
| Adaptive coverage | 304,080 | 0 | 0 | 258 |

The intersection columns use the continuous bicubic model as their reference. They are not physical accuracy estimates. The independent walking test fixes the same 285,726 target pixels in all four masks. In each XY slice, group targets with eight-connectivity. Start at the best possible one seed per group and walk using four-connectivity through the tested mask. Count targets outside that seed's reach. This isolates the difficulty of following a sampled trace by edge adjacency. A simple bridge adds one pixel for each sampled checkerboard, preferring the candidate with more occupied 3D face neighbours. This cheap heuristic solves the walking task at the cost of geometric mistakes. Dilation also joins otherwise separate groups, with 55 cross-group links. All four variants already have a single six-connected component per cube. The 258 remaining misses are all in the middle Paris 4 cube. There is no claim that three-dimensional connectivity improved.

![Native CT, sampled labels, adaptive labels and dilation](ct_comparison.png)

Images show the sampled checkerboard nearest the named anchor with a nonzero CT voxel within two XY pixels. Paris 4 contains extensive zero-valued regions, including a blank central illustration. Its panel uses the third anchor instead. Of its 3,806 additional positions only 842 have nonzero CT intensity. All three cubes remain in the geometric results. A voxel can be on an interpolated chart and lack visible scan signal.

To reproduce with Python, Pillow, NumPy, SciPy and numcodecs installed:

```sh
make fetch-ct    # four pinned meshes, 12 CT chunks, five small upstream headers
make verify-ct   # checks the headers, compiles a separate probe, repeats both tests
python -B compare_ct.py --check --crops .build/cubes
```

`inputs_ct.py` pins every optional input by SHA-256 (24,692,334 additional bytes). PHerc. 172 uses Blosc/Zstd; other CT chunks are uncompressed. Local run: NumPy 2.6.0, SciPy 1.18.1, numcodecs 0.18.0, Pillow 13.0.0. Allow about 500 MB of scratch space. `--crops` writes a new folder of research-only NPZ files, including ZYX origin, pitch in µm, chart window and all masks. `--write` regenerates the JSON and figure. Only the driver, measurements and derived figure are included here. The external headers, CT bricks and mesh inputs remain subject to their source terms.

## Geometry and error bounds

1. Follow the public [TIFXYZ sampling conventions](https://github.com/ScrollPrize/villa/blob/4d992c060f542cb752879f5185bbf6e938a22e83/vc_reader/src/cpp/grid/derivatives.hpp). A cell needs four finite, nonnegative, unmasked corners. Partial derivatives are centred with two valid neighbours and one-sided with one. The twist averages the two mixed differences. A cell owns `[0,1)` on each parameter, including the outermost right/bottom edges of the full grid only. XYZ stays in voxel units. Pixels are indexed by `floor(p+1/2)` and points outside `[0,shape-1/2)` are discarded.
2. For a corner with inward parameter signs `s,t` and value `P`, the four corresponding Bézier controls are `P`, `P+s*Pu/3`, `P+t*Pv/3`, and `P+s*Pu/3+t*Pv/3+s*t*Puv/9`. Each point on the bicubic surface is a convex combination of the 16 controls. Coordinate bounds therefore give a superset of possible voxel indices.
3. At each node mark the included corners. Prune only when every candidate already has a witness or is separated from the control hull. For a box spanning at most two indices per axis, an integer direction is chosen from the patch edges. A voxel's projection is bounded by its centre plus or minus half the L1 norm of that direction. Disjoint projected intervals rule out an intersection. The direction may be approximate; the interval test uses integer arithmetic and respects the excluded upper faces. Remaining nodes split at both midpoints. At the depth cap, all remaining candidates are flagged as uncertain.
4. Coordinates must be representable as multiples of `2^-24` after scaling, in `[0,65536]`. The common initial denominator `72·2^24` covers derivative and control fractions. Each midpoint split multiplies it by 64. Through depth 13, numerators are exact signed 128-bit integers: with `C=65536`, controls have absolute value ≤`(1+2/3+2/9)C` in coordinate units. At depth 13 the denominator is `9·2^105`, leaving headroom for midpoint sums. The optional slab uses origin-relative offsets below two voxels and coefficients of magnitude at most 4096.
5. Beyond depth 13 the denominator stays fixed. Each integer midpoint rounds down, adding at most half a numerator unit of error. Six sequential averages along a path per level give a one-sided slack of `3·(depth−13)` numerator units. Bounds, slab projections and witness tests include this slack. A corner is positive only when its enclosure stays inside one voxel. An unresolved point near a tangent or a half-open edge may remain at any finite depth.

The baseline follows the [documented densest-edge rule](https://github.com/ScrollPrize/villa/blob/4d992c060f542cb752879f5185bbf6e938a22e83/vesuvius/src/vesuvius/label_processing/voxelize_objs.py#L366-L420), with `ceil(4 max_edge)` steps in each direction. Both methods evaluate the same ideal polynomial over stored float32 vertices; the uniform implementation uses rational Bernstein weights. This isolates sampling effects, so counts can differ from the organizer's float32 implementation at ties. No official runtime or score is claimed. [Related work #3183](https://github.com/ScrollPrize/villa/pull/3183) targets faster reproduction of the uniform labels. This implementation changes coverage and does not reproduce normal, frame or overlapping-label precedence outputs.

### Resource limits

The program caps grids at 10 million vertices, active block payloads at 256 MiB, recursion depth at 28, subdivision visits at 250 million, and uniform evaluation at 500 million points or 4096 subdivisions per axis. Very long edges and degenerate patches may reach these guards. Use a smaller `--window` or a coarser level in that case. A failed run does not constitute coverage evidence. Export also needs temporary local space for unpacked touched blocks (roughly 338 MB for the native PHerc. 211 example). The CLI takes single-plane float32 coordinate TIFFs, with optional integer-scale mask, identity axes and zero origin.

## Attribution and status

Source data: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge. [Data and attribution instructions](https://scrollprize.org/data) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The mask images are derived views; the underlying data and derived images retain their noncommercial attribution terms. [samples.json](samples.json) lists all source paths, digests and native dimensions. Append each mesh path to the S3 bucket URL; the scan dimensions are from the matching `volume/0/.zarray`.

The coverage implementation is original work based on the public mathematical and file-format descriptions. The optional comparison driver calls the upstream kernels; it does not replace any part of the production algorithm.
