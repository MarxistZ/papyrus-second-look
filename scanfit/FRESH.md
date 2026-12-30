# Follow-up comparison on seven previously unused target charts

Local plan, 29 December 2026 UTC. No external registration or trusted timestamp. The geometric method and the first twelve square examples had already been inspected. This follow-up asks whether their CT effect survives a change of locations, windings and aperture size.

## Fixed method

The development table `sensitivity.csv` records three penalty pairs and five step fractions including no change. The first run in `screen.csv` used 0.025, 0.055 and the full step; notably the extra w038 example became worse. Among the screened alternatives, 0.005 magnitude, 0.15 curvature and half the bounded correction had the lowest 12-square mean. Use these fixed settings, eight subdivisions and a five-voxel tanh cap before multiplication. Use the same half correction on edge panels, although the three development panels favoured a full step. All values are in the chosen CT level's voxels. No fit on the follow-up references. Cases that lack signal use zero adjustment. The base estimator and vetoes are unchanged.

## Locations and data

The seven target/guide triplets in `triplets.json` have no chart in common with one another or the original geometry and parameter screens. Targets PHerc0139 029/039/051, PHerc0172 059/071/083 and PHerc1667 012 each use the immediately adjacent turns. For PHerc1667 011 choose the earlier catalogue ID of two versions. Use the same public volumes, sampling steps, registration, CT pyramid levels and licences as the geometry study. These are new charts on three familiar specimens. In particular only one triplet belongs to PHerc1667. A common scan location or related original tracing process may introduce dependence.

For each target select the first **two nonoverlapping 21 × 21** fully measured windows in a NumPy default RNG permutation of valid centres in row-major order. Seed: `30261229 + 1000 * numeric scroll number + turn`. Selection uses validity only. Stride one except stride three on PHerc1667, starting at index zero. Compile chunk requests only from the geometry predictions at the fixed 8 subdivisions and a six-voxel margin. The CT inputs are unchanged raw public data. An expected missing block may be filled only under the prior PHerc1667 rule (404, confirmed absent, metadata zero). A download error or data budget failure must be recorded, never replaced with a filtered location.

For each window, compare:

* **Interior**: hide rows and columns 4 through 16 inclusive (169 sites) with four intact sites on every side. Fourteen cases.
* **Open edge**: hide rows 0–7 using rows 8–11 as the sole measured anchor, reversing the chart rows before fitting. Separately hide rows 13–20 using rows 9–12 as the sole anchor. Both are full width (168 sites each). Twenty-eight cases. Within a window the two panels share anchors and the interior task overlaps with both. Do not combine these counts as independent samples.

## Measures

Within each task class compare the unrefined geometric estimate to the CT correction on all selected cases, including holds. The primary measurement is mean absolute displacement in µm along the hidden reference normal, averaged per case then equally over cases. Report means by turn, changes in mean XYZ distance, the per-vertex >100 µm count, reversals, intersections and the fraction that remains eligible for human inspection. Also include elastic, elastic midpoint and their 50:50 mix for context. Record adverse cases. Only review a proposal when both the original and the new versions pass the checks; never override an original hold. This is a small engineering replication, not a test of ink reading or physical ground truth.
