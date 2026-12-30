# A second test: move the open edge

Local plan, 30 December 2026 UTC. The results of [the first seven triplets](FRESH.md) were known when this was written. There is no external preregistration. That test reused parts of the same chart window for its interior and two edge tasks. It also compared a method with CT access to geometry-only controls. Here we change both conditions. No parameter search on the new cases.

## Question

Does the **same** local CT update reduce absolute normal error when the only measured rows are on the top, bottom, left or right of the missing panel? Compare to the same geometry with no CT. Also apply the **identical** update to the uncorrected elastic midpoint and the elastic fit without guides. Treat the difference between these starting surfaces separately from the benefit of the CT step.

## Before measuring

* Use the remaining disjoint runs of consecutive windings on the same registered, publicly licensed scan levels, consuming triples in ascending order. No target or guide file from development, the original geometry study or the first CT follow-up may recur. PHerc0139: 045, 058. PHerc0172: 053, 062, 065, 074, 077, 086, 089. Take the winding on either side as the two guides. PHerc1667 has no unused triple. No inference to new specimens.
* At each target select six **non-overlapping** 21 × 21 fully measured windows, including the collar. Take the first six in a permutation of valid top-left corners, row-major before permutation, with NumPy `default_rng(20261230 + 1000 * scroll_number + winding)`. Only the validity mask may influence the selection. Assign in order: missing bottom, top, right, left, interior square, interior diagonal strip. No selection using the fit, the scan or the scores. Locations in the table refer to the top left of the 21 × 21 source window, before rotation or cropping.
* For each edge, orient the missing end towards increasing row number and take only the last 12 rows: four intact, then eight hidden, all 21 columns. No other vertices from the target go into the estimator. For interiors, keep the four-site perimeter intact. Inside it hide all 13 × 13 sites for the square; restrict to `abs(row - column) <= 4` for the strip.
* Get the union of the raw, uncompressed 128³ CT blocks needed for trilinear sampling on the three geometric predictions, including a six-voxel margin. Sampling uses no reference positions. Verify object digests. Record any input failure; no replacement case. Limit this cohort's combined mesh and CT cache to 3.2 GB. Do not reduce the sample to meet the budget.
* Use eight subdivisions and a single half update after the five-voxel tanh bound, with magnitude penalty 0.005 and bending penalty 0.15. No gradient evidence means zero update. Never use the reference to select the direction, sign or size of any correction. Keep the original review gates, then test the adjusted candidate independently. A failed base estimate can never become eligible. Score the held estimates too.

## Measures

Primary: equal-case mean of the per-panel mean absolute normal error in micrometres, on **all 36 edges**, comparing the rim-corrected estimator before and after CT. Score interiors (18 cases) separately. Also report absolute XYZ error, sites over 100 µm, per-turn and per-direction results, reversals, guide intersections on each diagonal convention, number held and errors on a common reviewable subset. Report the controls including matching CT access, even if they win. Compare the same raw scan evidence to several different starts; a CT fit does not establish the right winding.

Each triple is one cluster. The two specimens contribute different numbers of turns. Give both specimen means and the pooled result; report failures, not a population confidence claim. These scores compare masked **existing** releases, with shared reconstruction histories, against their recorded positions. They do not measure readable text, newly traced area, or field performance.
