# Reproduction

Run from the directory containing `solver.py`. Tested on arm64 macOS with CPython 3.12.13. A CPU suffices. Use a new directory for generated results. Only the data fetches require the public bucket; no account, notebook execution, API key or model service is required.

## Environment

```sh
uv --no-config venv --python 3.12 .venv
uv --no-config pip install --python .venv/bin/python --only-binary :all: -r requirements.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
```

The four pinned packages suffice for the uncompressed public examples. The scripts are ordinary modules with no installer, dynamic plugin loading or upstream dependency. For a quick start use only the first step (~8 MB of meshes).

## 1. One reproducible repair and regression checks

```sh
.venv/bin/python download.py --split dev
.venv/bin/python demo.py --work example
.venv/bin/python tests.py
.venv/bin/python conflict_selection.py
```

`demo.py` takes the first development square on PHerc0139 w036, blanks its 529 center vertices and writes `example/masked.tifxyz`. It runs the same review procedure as `repair.py`, reads the result back from disk, checks all unchanged float32 bits and saves `example/review.tifxyz` and `example/readback.json`. Expect approximately **13.19 µm** mean absolute normal error and **13.61 µm** mean XYZ error. This is a development example. Use a new `--work` path on repeat runs.

To check the actual CLI with the same masked input and two flanking windings:

```sh
.venv/bin/python repair.py example/masked.tifxyz \
  cache/PHerc0139/w035.tifxyz cache/PHerc0139/w037.tifxyz \
  --box 56 38 31 31 --shape-zyx 20974 6621 6621 --out example/second-review.tifxyz
```

## 2. Fixed geometry experiment

```sh
.venv/bin/python download.py --split test
.venv/bin/python benchmark.py --split dev --output rerun/dev.csv
.venv/bin/python benchmark.py --split test --workers 1 --output rerun/holdout.csv
.venv/bin/python summary.py rerun/holdout.csv rerun/summary.md
.venv/bin/python examples.py --work rerun/three-scrolls
```

The complete mesh input is roughly 522 MB. The 900-case test took about 5½ minutes in one worker in the original run. Use `--workers 2` if appropriate. All cases must be scored. `--skip-vc` is for development and gives an incomplete table. The CSV stores the score of the named method on each row; diagnostic fields beginning `guided_`, `vc_`, and the `hold` decision describe the same case and are repeated across method rows. Coordinates are evaluation-grid indices, with zero origin. For stride three multiply row and column by three to locate a source node. `examples.py` writes the first held-out square per specimen as masked, control, review and reference crops. The controls are for comparison only. The review copies go through `repair.run` and a second bit-for-bit check against the estimate.

## 3. Fixed CT comparisons

```sh
.venv/bin/python ct_cases.py --split natural --fetch --out rerun
.venv/bin/python ct_cases.py --split test --fetch --out rerun
.venv/bin/python ct_cases.py --split extra --fetch --out rerun
.venv/bin/python existing_view.py --fetch --out rerun/figures/existing.png
```

These commands use about 1.92 GB of additional local cache. Run `ct_cases.py` with `--plan` to see requested sizes before downloading, or omit `--fetch` to reuse a complete local cache. They render the whole fixed sample, including poor results. A 404 is only treated as an absent zero-filled Zarr block in the documented [special case](DATA.md). Truncation, missing input, size and hash errors stop the run. The files in `rerun/figures` contain resampled CT data under the data terms.

## 4. Independent rerun of geometry and supplemental checks

```sh
.venv/bin/python verify_output.py --holdout rerun/holdout.csv --out rerun
.venv/bin/python native.py --output rerun/native.csv
.venv/bin/python existing_holes.py --work rerun/existing --output rerun/existing_holes.csv
.venv/bin/python blend_check.py --out rerun
.venv/bin/python additional.py rerun
.venv/bin/python ../evidence/export_check.py --cache cache --local-fit --out rerun/exports.csv
.venv/bin/python ../evidence/compare_runs.py rerun
```

`verify_output.py` refits the geometry, checks four methods' per-hole means against the first run with a 0.01 µm tolerance, and checks geometry against guide triangles. `native.py` uses 100 extra disjoint native-pitch holes on PHerc1667. `existing_holes.py` enumerates all 8-connected enclosed gaps on the full-resolution target files and calls the real exporter for each. `blend_check.py` makes two additional controls from the elastic predictions. These checks leave `holdout.csv` unchanged. For cross-platform comparisons use numeric tolerances rather than expecting identical PNG bytes, iteration counts or optimizer termination near a threshold. A changed input object should be investigated, never silently replaced.

`export_check.py` replays the 233 original offers on full evaluation grids with the [current exporter](../evidence/README.md#replaying-the-current-exporter). With `--local-fit`, a second invocation of the same solver reads the masked benchmark crop directly. Every float32 coordinate in each exported crop must match this local prediction bit for bit. The surrounding chart must be unchanged. Add `--maps` after building the coverage worker to check the Zarr output as well.

`compare_runs.py rerun` pairs the new holdout, blend, crossing and export tables with the originals and checks the local export scores against your local benchmark. Use a single numerical environment for every step. The [Linux replay](../evidence/linux-arm64/README.md) includes the tables for an example comparison. To check against the archived macOS scores at the original 10⁻⁶ µm tolerance, omit `--local-fit` and choose a separate output file. That stricter check can stop at the first square on Linux.

## Reuse on a local chart

Supply three registered, **different** four-file TIFXYZ directories in the same CT frame. They must have float32 coordinate planes, isotropic matching scale and `(-1,-1,-1)` missing vertices. For an existing opening, indicate a single rectangular selection with `--box ROW COL HEIGHT WIDTH`, including an intact collar at least four sites wide. Select a box of 9–48 sites per axis, with at most 1,800 missing sites. Only one 8-connected opening is allowed. `--shape-zyx` is the actual volume shape. The exporter checks the edited region and accepts targets up to four million sites and guides up to ten million each. It rejects validity masks, extra TIFF channels and compound charts; never discard a mask to force a run.

Start by omitting `--out`. A reviewable estimate returns status `REVIEW`, exit code 0. A held estimate returns `HOLD`, exit code 2; no copy is written. An input error also exits 2 with a diagnostic. With `--out` a reviewable proposal is written to a fresh path, using a fresh UUID, updated bounds, unchanged scale, and `meta.json.wrapfill` recording the replaced grid positions and input digests. Computed parent metadata is intentionally omitted. The source is never overwritten. Existing vertices can only be re-estimated in a separate copy with explicit `--refit` or `--conflict`. Extra non-TIFF sidecars are not propagated.

For an experimental extension on a whole chart use `--edge` and specify the missing direction. For `--panel` use a standalone cropped chart and select the entire width: exactly four measured top rows followed by 5–12 entirely missing rows reaching the bottom edge. A crop cannot check distant parts of the original target. See the [complete workflow](../USAGE.md) for examples, refits and CT.

Open any proposed copy separately with the matched scan and neighbor surfaces. Compare the fibers and multiple adjacent XY sections through the opening. An acceptable grid can still be on a different sheet; do not combine it into a master chart without checking. The [direct Ceres comparison](../native/README.md#reproduce) runs a single inpainting function in isolation. Native VC3D desktop import and ink-reading improvements have not been validated.
