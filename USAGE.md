# Repair and inspection guide

The target is a single TIFXYZ chart. The two guides are its immediate neighbouring turns in the **same registered scan**. The geometric method works without CT. If available, you can ask for a small CT correction or inspect the result in a local browser. Always use a new output directory. There is no automatic merge.

## Review two cases without installing anything

Download [w048](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w048.html) and [w055](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w055.html) from the repository and open each file locally. The scan and overlays are embedded.

1. **w048, Z = 4718.** Follow the blue trace on the left where it meets the gold guide. Press **G** to isolate the target, then **H** to see the CT alone. Step through nearby slices with ← →. Compare the turquoise proposal on the right. The two panels always show the same physical plane. The crossing count refers to the complete 3D selection, which extends outside the displayed crop.
2. **w055, Z = 6979.** The reference was hidden from the fit. Compare its orange trace to the turquoise proposal across the dark interval. Click **Locate largest error**, then **Go to start**. The two positions belong to the same chart vertex, three slices apart after rounding. The geometric checks passed here. This example shows why the decision still requires inspection.

## Setup

Use CPython 3.12, a little-endian machine, `make` and a C++20 compiler supporting `__int128` (tested on arm64 macOS with Apple Clang). From the repository root:

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r repair/requirements.txt zarr==3.1.5
make -C coverage CXX=c++
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
```

For geometry-only dry runs and standalone TIFXYZ copies, the four [Python dependencies](repair/requirements.txt) suffice. The integrated command uses the compiled CPU worker to generate sparse coverage. Zarr is used for viewing and `numcodecs` for compressed CT.

## Start from an actual gap

```sh
python gap_demo.py --fetch
```

Open `actual-example/PHerc0172-w070.html` locally. The public w070 chart has four missing samples inside the displayed region. Inspect the interrupted original on the left, a provisional fill on the right and the measured turns on either side. Press **G** to hide the guides, **H** to hide all overlays. Step through Z with **←** and **→**. Click a fibre and zoom to **2×** or **4×**. The 17 sections show only part of this patch.

The command downloads 39,088,653 bytes, including three charts, one native Zarr array descriptor and nine CT blocks. It generates `geometry/` and `refined/` with separate review copies. The latter moved the four estimates by a mean of 6.22 µm relative to geometry; **the correct positions are unknown**. Both versions preserved all 483,850 other positions. [Full study with real missing coordinates](scanfit/REAL_EXTRA.md).

To repeat just the fit and viewer through the general commands, use the downloaded inputs:

```sh
python inspect_gap.py actual-cache/PHerc0172/w070.tifxyz \
  actual-cache/PHerc0172/w069.tifxyz actual-cache/PHerc0172/w071.tifxyz \
  --box 221 38 10 10 --shape-zyx 20820 6700 9100 --voxel-um 7.91 \
  --ct actual-cache/ct/PHerc0172/0 --out my-inspection
python review_stack.py --review my-inspection --ct actual-cache/ct/PHerc0172/0 \
  --guides actual-cache/PHerc0172/w069.tifxyz actual-cache/PHerc0172/w071.tifxyz \
  --xyz 2560 4608 9335 --out my-inspection.html
```

This CT array is **partial**. The explicit centre keeps the viewing cube inside the nine downloaded blocks. The default centre may need additional blocks. An ordinary sparse Zarr reader may silently return the fill value in unfetched regions. Second Look requires all requested local CT blocks.

## Choose a region

Coordinates are zero-based chart **row, column, height, width**. The scan extent is **Z Y X**, the stored coordinates and viewer centre are **X Y Z** in native voxels. `--voxel-um` is native isotropic scan pitch, independent of the spacing between chart vertices.

| Situation | Selection | What is fitted |
|---|---|---|
| An existing interior hole | `--box ROW COL H W` | Exactly one 8-connected set of missing sites, surrounded by an intact four-site collar inside the box. |
| A measured region looks wrong | `--refit ROW COL H W` | Only this rectangle. The program adds four measured sites on each side, then hides the rectangle in memory. |
| A measured turn may cross a neighbour | `--conflict 1` or `--conflict 2` | One measured region ranked by the count of conflicting sites. The printed box includes the collar. [How it is selected](evidence/CONFLICTS.md). |
| A genuine open edge | `--box ROW COL H W --edge up` | Four measured rows followed outward by 5–12 completely absent rows. Choose `up`, `down`, `left` or `right` for the **missing** direction in the original chart. The box always starts at its top left. |
| A standalone test panel | `--box 0 0 12 21 --panel` | In this example four measured top rows, then eight missing rows. Checks can only see the supplied crop. Prefer `--edge` with the whole source chart when available. |

For an existing hole or refit the output chart has the original dimensions. For `--edge` the output is a **separate oriented panel**, with measured rows at the top. XYZ stays in the original scan frame. Its `source_box_rc_hw` and `edge` in `review.json` record the mapping. No seam outside the panel has been evaluated. Never paste it onto a master chart without checking the rest of the winding. Blank padding alone does not imply a recoverable surface.

### Try a measured conflict

```sh
python conflict_demo.py --fetch
python inspect_gap.py conflict-cache/PHerc0139/w048.tifxyz \
  conflict-cache/PHerc0139/w047.tifxyz conflict-cache/PHerc0139/w049.tifxyz \
  --conflict 2 --shape-zyx 20974 6621 6621 --voxel-um 9.362 --out inspect-w048
```

The first command reproduces all three [development conflicts](evidence/CONFLICTS.md) in 16.4 MB and writes `conflict-example/PHerc0139-w048.html`. On the second command, replacing `--conflict 2` with `--refit 96 83 15 24` yields the same fitted coordinates and change map. Use a different `--out` name. Using `--conflict 1` on this chart should yield a hold. The largest regions are often precisely the ones where the adjacent turns are unreliable.

### Repeat the CT edge example

```sh
python edge_demo.py --fetch
python inspect_gap.py edge-example/masked.tifxyz \
  edge-cache/PHerc0139/w038.tifxyz edge-cache/PHerc0139/w040.tifxyz \
  --panel --box 0 0 12 21 --shape-zyx 20974 6621 6621 --voxel-um 9.362 \
  --ct edge-example/partial.zarr --out my-panel
python review_stack.py --review my-panel --ct edge-example/partial.zarr \
  --xyz 3624 4560 7479 --out my-panel.html
```

The 48,941,144-byte download includes 16 CT blocks used for fitting and five more for display. `edge-example/PHerc0139-w039.html` includes both fits and the trace withheld for scoring. The separate local viewer command has no hidden reference. For genuine missing edge data, see [the w059 and w012 examples](scanfit/REAL_EXTRA.md).

### Repeat the large square example

```sh
python review_stack.py --example --cache cache --fetch --out square.html
```

This ~24 MB sample hides 529 measured sites on PHerc0139 w026, then compares the rim and blend estimates against those sites. CT only enters the display. Each example supports re-running without `--fetch` on its own populated cache. Use `--out` with a fresh destination on repeat runs.

### Inspect the largest error that passed review checks

```sh
python review_stack.py --failure --cache failure-cache --fetch --out failure.html
```

This downloads 15,462,305 bytes for [PHerc0139 w055](evidence/README.md#when-a-review-copy-is-wrong). The test strip had the largest pointwise normal error among the 232 large-gap review copies. In `failure.html`, choose **Locate largest error** to jump to the estimated position, then **Go to start** to see the hidden reference three slices away. **Reset view** returns to the shared middle slice. On either slice use **H** to inspect the underlying CT.

## Input checks

- Supply three distinct single-surface directories containing `meta.json`, `x.tif`, `y.tif`, `z.tif`. Each plane must be float32. Missing samples use `(-1,-1,-1)`. Other invalid samples, masks, extra TIFF channels, compound charts and previously exported proposals are rejected. Only core coordinates, scale, updated bounds, a new UUID and review provenance are written.
- Grids may have different shapes and UV origins. Scales must match and be isotropic. The target limit is four million sites and the guide limit ten million per chart. Ranked conflict discovery is limited to one million target and four million guide sites. The box including its collar is 9–48 sites per axis with at most 1,800 unknowns. A refit can span 1–40 measured rows and columns.
- Check volume identity, orientation and registration yourself. Equal shapes and scales cannot identify the correct specimen. The program checks scan bounds in the selected region. The same-chart veto compares the new triangles against **all intact unselected cells in the supplied chart**, even across far apart chart indices. A crop limits this protection. A final test checks distinct new cells against one another. Grazing, coplanarity, contacts between vertices or edges, tears and wrong-sheet fits can escape these tests.
- `--ct` points to a local **array** directory with `.zarray`, usually `scan.zarr/0`. Use C-order ZYX uint8 Zarr v2 with no filters and raw, blosc, zstd, zlib or gzip compression. `--ct-factor 1`, `2` or `4` describes downsampling relative to the native XYZ frame. Specify the native `--shape-zyx` and pitch even for a coarser fit. The expected array shape is the native shape divided by the factor, rounded up. No translations or rotations are supported. We check `_ARRAY_DIMENSIONS` and immediate parent NGFF declarations when supplied. Relative scale (the Challenge convention) or an absolute micrometre scale must agree.
- The local viewer always reads **native** CT. For a native CT fit it checks the array descriptor and overlapping decoded blocks against the fit. For coarser fits, confirm native registration manually. Optional `--guides A B` needs the original guides in the original order.

## Decisions and files

`HOLD` returns exit code 2 and writes **only `review.json`** through `inspect_gap.py`. It can indicate poor support, non-convergence, geometric distortion or a strict triangle intersection. When CT was requested, a geometric veto prevents scan-block reads. A shifted result needs a second clearance. Insufficient signal preserves the numeric estimate and blocks a CT export. Invalid inputs also return 2 with a diagnostic and no integrated output. The geometry-only `repair/repair.py` omits the voxel map: omit `--out` for a dry run or use a new TIFXYZ directory. Its holds write no chart.

`REVIEW` returns 0. Inspect the JSON decision, `review.tifxyz` and sparse `changes.zarr` **before considering any edit**. Review metadata includes digests of the observed inputs, proposed coordinates and stored map, selected indices and, for refits, the original coordinates needed for readback. The viewer rejects altered packages. These checks detect accidental changes; they cannot establish physical correctness. The optional [priority model](triage/README.md) excludes CT fits, refits and panels.

`cross_any` counts affected quads intersecting a guide. `target_intersections.cross_any` counts those intersecting an intact part of the target. `patch_cross_any` counts affected quads intersecting one another. A missing field means the check did not run. A review copy requires zero on all three. For CT fits `before_ct` records the same tests on the starting geometry.

The change map uses native ZYX and NGFF 0.4 metadata. Only the selected grid cells were evaluated. A cell near the rim may change through altered derivatives. Read bit flags with bitwise AND:

| Bit | Meaning |
|---:|---|
| 1 | Witness on the original interpolated surface |
| 2 | Witness on the proposed interpolated surface |
| 4 | Geometrically unresolved on the original |
| 8 | Geometrically unresolved on the proposal |

Thus `3` means both have witnesses at this voxel. Treat unresolved positions as unknown. Outside the window, zero carries no information. Guide lines in HTML are display-only cuts through measured triangles. Shared pixels do not certify a physical intersection. [Coverage model and tests](coverage/README.md).

## Measure and revisit a point

1. Click either section to pin a voxel in both views. For keyboard use, focus a section with Tab, press Enter to pin the centre and use Shift + arrow keys to move by one voxel. Use ← → without Shift to change depth. Escape clears the pin and ruler while a section has focus.
2. Choose **Measure from pin**. The amber ring marks the starting point on its original slice. Choose another point, optionally on a different slice. The distance is the straight line between native voxel centres, including the Z separation, multiplied by the stated isotropic pitch. It does not measure distance along a curved sheet. **Go to start** jumps to the first point.
3. Expand **Record or reopen an observation**, type a note and choose **Save observation**. The local JSON contains XYZ, native CT intensity, coverage bits, chart identifiers, crop digest and comment. With the ruler active it includes both endpoints and the distance in µm.
4. Open the same HTML and choose **Open observation** to restore the point, slice, measurement and comment. The viewer checks the chart, stack, stored sample values, bounds and measurement before moving the pin. Save and clear any different note in the text box first. The file stays in your browser. Keep scans and notes private unless you have permission to share them.
