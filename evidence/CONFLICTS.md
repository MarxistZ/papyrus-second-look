# A second trace for an existing layer conflict

The released PHerc0139 w048 surface and its w047 neighbour cross in a region where the measured grid looks continuous. The [offline viewer](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w048.html) shows both of them at Z = 4718. **Either input may be wrong.** The proposed path through this tangle clears the guide under four triangulation choices. Follow the nearby fibres with the overlays hidden before interpreting the result.

![Unmodified w048 on the left, proposed repair on the right. Both panels show the same w047 and w049 sections.](../inspection.png)

## Reproduce from the full published charts

```sh
python conflict_demo.py --fetch
```

After [setup](../USAGE.md#setup), this downloads six public meshes and four CT blocks (16,423,735 bytes). It reruns all three [development selections](../repair/regions.py). The [finder](../repair/conflict_selection.py) looks for measured sites where two reliable adjacent tangent planes are on the same side of the target. It groups nearby sites and ranks bounded regions by flagged site count. The finder uses the original coordinates. After selection the fit sees only the measured frame and two guides. CT is read for display. No candidate is chosen by the quality of the proposed fit.

| Target · rank | Original guide crossings | After fit | Touched quads | Result |
|---|---:|---:|---:|---|
| w036 · 1 | 70 | 44 | 399 | HOLD |
| w048 · 1 | 199 | 54 | 1,085 | HOLD |
| w048 · 2 | 62 | 0 | 400 | REVIEW |

The examples were selected during development. The first two attempts write only their decisions. The third changes the 15 × 24 rectangle starting at row 96, column 83, leaving the other **121,476** sites unchanged. Its mean XYZ movement is 90.11 µm. It could have moved to another sheet. The [elastic midpoint also cleared this region](../repair/results/natural_crossings.csv). The [original CT plates](../repair/results/additional.md#existing-order-conflicts-on-development-turns) include all three attempts.

In the viewer, **G** toggles the adjacent guide sections; **H** hides all overlays. The crop uses the registered comparison's Z and snaps XY to the nearest 128-voxel boundaries (centre XYZ 4352, 2688, 4718). Blue and turquoise are witnessed voxels of the original and proposed interpolants. Gold and violet show the neighbouring meshes cut at native Z using the NW–SE diagonal. Red indicates a shared display pixel. The counts above come from strict 3D triangle piercings on affected quads, independent of the display resolution.

## How often does that work on other charts?

We then tried the two highest ranked bounded conflicts on each of **23 other native charts**, without looking for a better region when an attempt failed. All 46 inputs actually contained a strict guide intersection. Only **three** yielded review copies. Forty-three were held; six had a strict intersection with another part of the measured target as well. All full-chart and bounded-index counts agreed. All unselected coordinates were checked bit for bit on readback.

| Geometry | Quads intersecting a guide, out of 34,406 | Regions with any crossing | Fewer / more than input | Mean XYZ movement, µm |
|---|---:|---:|---:|---:|
| Measured input | 7,663 | 46 | — | 0 |
| Elastic midpoint | 3,559 | 43 | 42 / 4 | 70.61 |
| 50:50 blend | 4,662 | 43 | 40 / 6 | 56.01 |
| Rim correction | 5,049 | 43 | 40 / 6 | 50.34 |

The midpoint left fewer crossed quads. The three methods cleared the same regions: PHerc0172 w056 rank 1, PHerc0139 w045 rank 1 and PHerc0172 w077 rank 2. Only the rim fit went through the exporter. Its worst increase was 204 to 300 on PHerc0172 w086 rank 1, which was held. This check measures consistency against the very guides used to select and fit these regions. Movement has no known correct value here. The [blind comparison on concealed positions](../repair/README.md) addresses a different question.

[Local plan](CONFLICT_PLAN.md) · [Every attempt and hold reason](conflicts.csv) · [Replay](try_conflicts.py). The regions can overlap. PHerc1667 exceeds the conflict finder's native size limit. This test uses the mesh files from the [original](../repair/REPRODUCE.md) and [two CT follow-up](../scanfit/README.md) caches. No scan reads are needed to run it.

```sh
python -B evidence/try_conflicts.py --old-cache cache --cache fresh-cache \
  --directions-cache directions-cache --out repeat-conflicts.csv
```

Vesuvius Challenge, *CT Scans of Herculaneum Papyri*, Angelotti et al. · [Attribution and data terms](../repair/DATA.md) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Data transformations: chart selection, masking, fitting, CT cropping, overlays and comparison.
