# Additional CT at published openings · local plan

30 December 2026 UTC, before requesting additional scan data. This is a local
record without external registration or a trusted timestamp. The results of
the [natural-opening survey](NATURAL.md), including its same-chart veto, its
overlap supplement and the earlier w068 illustration, are already known.
The question is whether the locked update leaves any proposals for human
inspection at the selected openings. There is no coordinate reference there.

## Freeze all 34 placements

Take **every** row with `geometry_after_target=True` in the original
`natural-results/study/trials.csv` (31 edge panels and two enclosed gaps).
Keep the sole such row of `natural-results/supplement/overlaps.csv` as a
separate supplement. Check locations against `study/windows.csv`. All are
native stride one, including PHerc1667. Zero-based native origins below
are the locations of local (0, 0); positive local row points outwards on
an edge. Each edge is 12 × 21, with four measured rows then eight rows of
published missing entries. Use the original target and turns ±1 throughout.
Do not hide, pad or replace any observed coordinate.

| Scroll | Turn | Direction | Native starts (row, column) |
|---|---|---|---|
| PHerc0172 | 059 | up | (25, 450), (25, 452); supplement (25, 451) |
| PHerc0172 | 068 | enclosed | (602, 634), 9 × 9, one site |
| PHerc0172 | 070 | enclosed | (221, 38), 10 × 10, four sites |
| PHerc1667 | 012 | right | (960, 753) |
| PHerc1667 | 029 | left | (1547, 171), (1552, 171) |
| PHerc1667 | 031 | up | (202, 155), (192, 284), (192, 288), (57, 872), (57, 873) |
| PHerc1667 | 032 | down | (1871, 574), (1871, 579) |
| PHerc1667 | 032 | right | (904, 1541), (906, 1541) |
| PHerc1667 | 032 | left | (1258, 135), (1279, 135) |
| PHerc1667 | 033 | up | (18, 973), (18, 978) |
| PHerc1667 | 033 | right | (1478, 707), (1484, 707), (821, 1475) |
| PHerc1667 | 035 | right | (1399, 1593), (1514, 1593), (1523, 1593), (1070, 1606) |
| PHerc1667 | 035 | left | (1744, 191), (1746, 191), (1209, 54) |
| PHerc1667 | 036 | left | (1705, 1300), (1406, 70) |
| PHerc1667 | 037 | down | (1474, 665) |

## Acquisition and analysis

1. Regenerate `fresh_test.requirements` from `guided` alone, with eight
   subdivisions, a six-voxel margin and all trilinear neighbours. Freeze the
   keys before acquisition. The survey reports 188 missing block requests
   even counting repeats (376 MiB), so take all cases. Cap additional CT
   at **650 MiB**, counting 128³ raw bytes per distinct requested block,
   including confirmed sparse fills. Deduplicate, reuse verified local
   blocks and record the balance. No extra scan requests for figures.
2. Use only the public Vesuvius Challenge open-data S3 bucket via HTTPS:
   PHerc0172 volume 20241024131839 level 0 and PHerc1667 volume 20251217075048
   level 2, as in `repair/scans.json`. Validate metadata, bounds, exact keys,
   content lengths and SHA-256. A sparse zero requires an object 404, a
   confirming complete bucket listing and matching raw Zarr v2 metadata with
   zero fill. Never infer zeros from local absence or a transfer error.
   Keep a record of unavailable coverage and failures; no replacement cases.
3. Repeat `natural.assess_group` on every complete request with the same
   guides, `review`, scan bounds, bitwise anchor check and strict triangle
   tests against both guides and **all intact native target quads**, including
   remote chart regions, before and after CT. Use the existing `locked`
   estimator (penalty 0.005, bend 0.15, five-voxel tanh bound, one half-step).
   Require signal, nonzero movement and all checks at both stages. Retain
   every hold. No threshold changes, iterative retries of the fit or edits
   to the source charts. Report coverage, holds with reasons, affected quads
   and actual movement by scroll, opening type and cohort. Count placements,
   edge runs and distinct missing indices separately.
4. For every pair of panels sharing missing indices on the same chart, report
   the mean and maximum Euclidean separation of the predictions at those
   identical indices in micrometres, before and after CT where available.
   Flag pairs with two reviewable proposals. This diagnostic measures
   sensitivity to the crop. It has no effect on the checks.
5. Show the two enclosed gaps and the two previously nominated edges
   (w059 column 452 and w012), irrespective of result, where CT coverage
   allows. Also illustrate the first additional covered hold, if any,
   ordered by scroll, turn, row, column and direction. Use shared contrast
   for matched views and show where observations end. Displayed CT also
   informs the fit. No accuracy, area, readability or sheet-identity claims.
   Release only research diagnostics, code and credited derived views.
