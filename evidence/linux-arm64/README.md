# Repeating the geometry experiment on Linux

**Mean normal error stayed at 29.48 µm on the 540 large openings.** We repeated the same 900 masked windows on the same 12 target turns. The guide intersection screen offered the same 233 large openings for inspection. Individual coordinates, iteration counts and some rankings changed.

This is a check of numerical reproducibility on two arm64 environments. It adds no new scrolls or test cases. The original macOS results remain the reference for the study. The [Linux run record](run.json) identifies the environment, inputs and files.

## Geometry and crossings

Each column averages per-opening mean absolute normal errors in µm. The last two columns describe the *absolute difference between case means* across environments. A single site can differ more.

| Method | macOS | Debian | Median change | Largest change |
|---|---:|---:|---:|---:|
| Rim correction | 29.477581 | 29.477718 | 0.000137 | 0.030039 |
| Elastic midpoint | 36.134860 | 36.135109 | 0.000181 | 0.030491 |
| 50:50 blend | 32.550676 | 32.550743 | 0.000893 | 0.020283 |
| Target-only elasticity | 37.479592 | 37.479393 | 0.001669 | 0.057823 |
| Independent `vc` approximation | 65.386361 | 65.357394 | 0.001394 | 17.273770 |

The elastic midpoint rounds to 36.13 µm on macOS and 36.14 µm on Linux. Rim correction beat the 50:50 blend in 371 cases on both systems. Its biggest change was on `PHerc1667_w038_052_oblique`, from 91.149845 to 91.179883 µm. The much larger change in `vc` came from `PHerc1667_w029_051_strip` (113.27 to 96.00 µm). Both optimizations reported convergence. The [direct C++ kernel comparison](../../native/README.md) is a separate experiment.

For rim correction, 498 of 540 iteration counts differed. Both runs had 13,648 sites over 100 µm, with two case counts differing by one in opposite directions. One initial decision changed: the fraction outside the guide interval on `PHerc0139_w055_012_oblique` fell from 5/497 to 4/497, crossing the 1% threshold. Both runs detected 28 crossed quads there and held the case. Two other cases had changes of +2 and −2 crossed quads. All 900 decisions after the guide check agreed.

Files: [6,840 benchmark scores](holdout.csv) · [1,080 blend scores](blend.csv) · [development weight](blend.json) · [5,400 crossing checks](crossings.csv) · [three development conflicts](natural_crossings.csv) · [original study](../../repair/REPRODUCE.md).

## How far did individual predictions move?

We fitted all windows again on each system. Each fit had to reproduce its own benchmark's eight-decimal normal mean, normal maximum and XYZ mean, as well as the large-error and flip counts. We then measured the 3D distance between predictions at each withheld site, using the native CT pitch. A changed site has at least one different float32 coordinate bit.

| Shape group | Changed sites | Mean displacement (µm) | Maximum (µm) |
|---|---:|---:|---:|
| Large openings | 120,667 / 246,060 | 0.004459 | 0.398735 |
| Small openings | 151 / 8,820 | 0.000033 | 0.007785 |
| Open panels | 26,444 / 45,000 | 0.005933 | 0.424801 |

The largest change occurred at evaluation row 297, column 138 in `PHerc0172_w080_073_panel`. These are **differences between runs**. Error relative to the published chart can be much larger. The [case table](coordinates.csv) records the mean and maximum, the first site attaining the maximum, the evaluation stride and the two digests of the predicted sites in row-major mask order. Multiply the row and column by the stride for native chart indices.

We also rebuilt all five viewing examples. All 5,570,560 CT samples matched. The overlay bytes differed at 7 positions in w026, 4 in w039 and 22 in w055. The w048 viewer differed only in the output mesh digest. The w070 file was byte-identical. Small changes in fitted coordinates can affect which voxel a surface touches.

## Checking the saved coordinates

The old strict comparison stops at `PHerc0139_w026_000_square` on Debian: mean normal error is 9.28812865 µm here and 9.28812176 µm in the archived table. The difference exceeds the original tolerance of 0.000001 µm. That test remains available.

`--local-fit` asks whether the saved coordinates reproduce the same solver's predictions on the machine performing the export. It reuses the original 233 candidates, masks the benchmark crop again, builds guides from the source charts and computes a second fit outside the exporter. The readback must match every float32 bit of the local crop, and every site outside the selected region must remain unchanged. This check shares the solver and does not validate its physical accuracy. The usual guide, target and internal crossing checks remain active.

Both systems produced [232 review copies and one hold](exports.csv), with **51** copies containing at least one site more than 100 µm from the hidden reference along its normal. Every copy matched its local fit. All 232 XYZ digests differed between systems. The sparse change maps contained 286,327 nonempty blocks on macOS and 286,328 on Linux. Each run checked its own decoded blocks. We did not compare every map voxel across systems.

We also asked whether the original [inspection order](../../triage/README.md) was sensitive to these differences. With the same two original training scrolls in each fold, we substituted the held-out scroll's Linux measurements and labels. The learned ranking retained **59 of the first 60** cases. `PHerc0172_w056_012_oblique` replaced `PHerc0172_w056_000_square`. Both lists included 31 of the 51 large discrepancies. Ranking by iterations alone also retained 59 cases and found 28 discrepancies. This is a retrospective sensitivity check on the same 232 openings.

## Reproduce

From the repository root, use the [pinned Python environment](../../repair/REPRODUCE.md#environment), single-thread settings and a C++20 compiler. For the bundled results, no scans are needed:

```sh
python evidence/test_export.py
python evidence/compare_runs.py --priorities
python evidence/coordinate_drift.py report
```

For a fresh run, use a new `rerun` directory. The two download commands fetch the pinned meshes (about 522 MB); omit them if already cached. No CT data are needed for these commands.

```sh
python repair/download.py --cache cache --split dev
python repair/download.py --cache cache --split test
python repair/benchmark.py --cache cache --split test --workers 2 --output rerun/holdout.csv
python repair/verify_output.py --cache cache --holdout rerun/holdout.csv --out rerun
python repair/blend_check.py --cache cache --out rerun
make -C coverage CXX=c++
python evidence/export_check.py --cache cache --local-fit --maps --out rerun/exports.csv
python evidence/compare_runs.py --priorities rerun
```

The comparison pairs each method and window with its original location. It checks that the local export scores agree with the fresh run's guided rows and prints changes from the release. For an additional comparison with the original macOS scores, omit `--local-fit` and use a different output path. Exact solver paths may change with the platform and numerical libraries.

For the pointwise comparison, make one archive on each system using its own benchmark table, then bring both to the same machine. Give each output a new name:

```sh
python evidence/coordinate_drift.py predict --cache cache --holdout rerun/holdout.csv --out rerun/points.npz
# Rename the two independent runs first.npz and second.npz before comparing.
python evidence/coordinate_drift.py compare first.npz second.npz --out rerun/coordinates.csv
```

Derived measurements: [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Data credit and transformations](../../repair/DATA.md). AI assistants helped implement, run and document the comparison.
