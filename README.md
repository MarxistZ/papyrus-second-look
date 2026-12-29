# Second Look: repairing a scroll surface between two traced turns

When a tracer removes a suspect patch, the neighbouring turns can help fill the gap. Their midpoint can also be on the wrong sheet. This CPU tool measures the spacing error at the surviving rim, fits the missing region, checks for guide intersections and shows exactly where the proposed surface changes the voxel mask. **Every proposed repair needs human inspection.** The original chart is never overwritten.

[Download the offline CT example](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w026.html) · [Run a repair](#one-command-after-setup) · [Experiments and limits](#how-well-does-it-work) · [Code and data licences](#credit-and-scope)

![CT render and XY section for one masked patch of PHerc0139](repair/results/figures/PHerc0139_w026_000_square.png)

*First scheduled square on PHerc0139, winding 026. The middle row overlays the proposed sheet and the original hidden trace on the same CT slice. The complete set includes failures and a case with no CT signal.*

## Inspect the result without installing anything

Save [PHerc0139-w026.html](PHerc0139-w026.html) locally and open it in a browser. Both panels follow the same 17 native XY slices. Select **50:50 blend** on the left and **Rim correction** on the right. Move through Z with the arrow keys. Press **H** to hide the masks and follow the fibre in the scan. Switch either panel to **Hidden reference** to check the original traced course. Click a point to record an observation with its native XYZ coordinates. No scan or comment is sent to a server.

![Same native XY slice with hidden reference and proposed chart](inspection.png)

The example covers a 256 × 256 × 17 voxel region around the first scheduled square, with a completely blank starting mesh inside this crop. **Before repair** therefore displays unlabelled CT here. No withheld coordinate enters the fit. The CT region was chosen after scoring to illustrate use of the viewer. It is a small excerpt of one successful case; inspect [all planned comparisons](repair/results/additional.md) before judging performance.

## One command after setup

Use Python 3.12, a C++20 compiler with `__int128`, and a little-endian computer. In a fresh virtual environment at the repository root:

```sh
python -m pip install -r repair/requirements.txt
make -C coverage CXX=c++
python repair/download.py --split dev --cache cache
python repair/demo.py --cache cache --work first-example
python inspect_gap.py first-example/masked.tifxyz cache/PHerc0139/w035.tifxyz \
  cache/PHerc0139/w037.tifxyz --box 56 38 31 31 --shape-zyx 20974 6621 6621 \
  --voxel-um 9.362 --out first-inspection
```

The example fetches public meshes (~8 MB) and temporarily hides 529 known positions. The integrated path takes a target with one bounded opening and two different guide charts in the same CT frame. The bounding box is **row, column, height, width** with a four-site intact collar. `--shape-zyx` is the full scan extent. Use isotropic voxel pitch in micrometres. Check the [input restrictions](repair/REPRODUCE.md#reuse-on-a-local-chart) before trying your own charts.

`HOLD` writes `review.json` only (exit 2). A `REVIEW` directory also contains a separate `review.tifxyz` and `changes.zarr` (sparse ZYX, level `0`, NGFF 0.4 metadata). Open the new chart separately next to the original and inspect fibres and adjacent CT slices before considering an edit. The review copy is marked in its metadata so it cannot silently become a measured input to the fitter.

The change map covers **only cells in the selected window**. Bits 1 and 2 indicate witnesses on the original and proposed interpolants respectively. Thus 1 means original only, 2 proposal only and 3 common to both. A changed derivative can affect a cell near the rim even when its own vertices have stayed fixed. Bits 4 and 8 mark geometrically unresolved candidates on each surface; regard these positions as unknown. Zero outside the selected window carries no information about the rest of the scan. A witnessed intersection guarantees a geometric point on a chart, not a physical sheet or a safe training label.

### Optional local CT viewer

```sh
python -m pip install zarr==3.1.5
python review_stack.py --example --cache cache --fetch --out repeat.html
python review_stack.py --review first-inspection --ct /path/to/matched-scan.zarr/0 --out local.html
```

The example command checks a fixed set of three charts and nine CT chunks (~24 MB); omit `--fetch` to use a populated cache offline. Its native crop starts at ZYX (2373, 2532, 2586). The two additional comparison masks are computed with the same coverage kernel, separately from the fitted proposal. The initial contrast is the 1st–99th percentile of the crop. The original intensity at the cursor is preserved.

The local command needs your own matching, axis-aligned, isotropic uint8 ZYX **array** at native resolution. Check volume identity, spacing and registration yourself; equal shapes alone cannot establish a match. The viewer centers on a changed vertex close to the selected box center. Use `--xyz X Y Z` to visit a different part of the same repair. Each HTML contains literal scan samples and a small subset of the mask. Keep local exports private unless redistribution of the source data is permitted and properly credited. Notes download as separate JSON files with a crop digest, input digest, XYZ, intensity, coverage bits and comment.

## How well does it work?

1. **[Repair](repair/README.md)** — On 540 large masked openings in PHerc0139, PHerc0172 and PHerc1667, mean normal error was **29.48 µm**. The elastic midpoint measured 36.13 µm; a stronger follow-up 50:50 blend measured 32.55 µm. Mean CT render correlation on the 11 measurable planned squares was 0.562 versus 0.464 for the blend. One planned square was fully masked. Among 100 extra fine-grid cases on PHerc1667, the guide-free solver did better. See the [protocol](repair/PROTOCOL.md), [method](repair/METHOD.md), [all cases](repair/results/holdout.csv) and [supplementary comparisons](repair/results/additional.md).
2. **[Inspection priority](triage/README.md)** — Geometric checks allowed 233 proposals. Of these, 51 still had at least one normal error over 100 µm. In exploratory leave-one-scroll-out analysis, a logistic model put 31 of those 51 within the first 60 inspection slots; descending solver iterations put 28 there. The model lost on one specimen. It uses fit diagnostics only, is optional, and cannot override a hold or authorize an edit.
3. **[Voxel coverage](coverage/README.md)** — On a complete PHerc0211 segment the adaptive C++ worker recorded 673,641 intersections absent from a quarter-voxel pass through upstream `vc_reader` kernels. One float32-only position was absent from the adaptive mask. In a four-connected XY traversal check on 12 CT cubes from four scrolls, the unreached target count fell from 28,831 to 258. Simple bridging connected every target and added 576 positions outside the interpolated patches. The upstream headers are optional, separately fetched inputs for comparison. No official binary score is claimed.

These are measurements against **existing traces** or a specified geometric model. Natural holes have no known centre. The software has not demonstrated new readable text, ink accuracy or expert time saved. See the [failure examples](repair/results/additional.md#existing-order-conflicts-on-development-turns) before use.

## Testing and reproducibility

```sh
python check_pipeline.py --cache cache
python repair/tests.py --cache cache
python triage/study.py
make -C coverage test CXX=c++
```

The pipeline test checks every stored block of the development example, the unchanged input directories and a held repair. With `zarr==3.1.5` also installed it independently reopens the sparse array and verifies every stored block through the Python Zarr reader. The test never loads the full scan into memory.

The [repair reproduction guide](repair/REPRODUCE.md) includes how to recreate all 900 cases, checks on existing holes and CT renders. The [ranking plan](triage/PLAN.md) distinguishes the retrospective follow-up from the original geometry experiment. The [coverage instructions](coverage/README.md) include the exact arithmetic tests and optional native CT comparison.

## Credit and scope

AI coding assistants were used throughout design, implementation, experiments and writing. This is an independent research prototype, with no affiliation or endorsement by the Vesuvius Challenge. It is not a modification of VC3D.

**Licensing.** The original software and accompanying documentation are available under the [MIT licence](LICENSE). The MIT grant excludes the Vesuvius source data and data-derived material: CT samples embedded in the example, figures and screenshots, measurements, predictions and fitted parameters. These retain the [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) terms described below. The standalone [viewer template](stack.html) contains no scan samples. Independently obtained third-party libraries and the optional upstream comparison headers retain their respective licences.

Data: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge. [Source and attribution](https://scrollprize.org/data) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Figures, embedded CT excerpt, derived measurements and fitted parameters are for noncommercial research. Changes include cropping, masking, interpolation, rendering, labelling and fitting a review model. Full scans and meshes are not bundled. See [data rights](repair/DATA.md) and the [coverage sample manifest](coverage/samples.json).
