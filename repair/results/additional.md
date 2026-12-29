# Additional checks

The first section uses the CT cases specified in the plan. The triangle veto and the native-pitch experiment were added separately; none of these changed the primary predictions.

## Surface-aligned CT

Five samples per hidden UV pixel, compared to the same samples from the released mesh. NCC is a single Pearson correlation per crop over all five depths and hidden pixels. MAE is in 8-bit CT intensity levels. Averages here weight each crop equally. No intensity labels or ink model are involved.

### Squares

| Method | Cases | NCC ↑ | MAE ↓ |
|:--|--:|--:|--:|
| `plate` | 11 | 0.3304 | 32.351 |
| `elastic` | 11 | 0.4346 | 28.675 |
| `mid_elastic` | 11 | 0.4448 | 28.448 |
| `vc` | 11 | 0.2597 | 35.171 |
| `guided` | 11 | 0.5621 | 24.303 |
| `half` | 11 | 0.4641 | 27.665 |

| Case (figure) | Elastic midpoint NCC | 50:50 NCC | Proposed NCC | Proposed MAE | Nonzero ref. | Proposed NCC on nonzero ref. |
|:--|--:|--:|--:|--:|--:|--:|
| [PHerc0139_w026_000_square](figures/PHerc0139_w026_000_square.png) | 0.6669 | 0.5662 | 0.7674 | 16.951 | 100.0% | 0.7674 |
| [PHerc0139_w032_000_square](figures/PHerc0139_w032_000_square.png) | 0.4699 | 0.4752 | 0.4883 | 27.512 | 100.0% | 0.4883 |
| [PHerc0139_w042_000_square](figures/PHerc0139_w042_000_square.png) | 0.0880 | 0.1980 | 0.3900 | 30.300 | 100.0% | 0.3900 |
| [PHerc0139_w055_000_square](figures/PHerc0139_w055_000_square.png) | 0.4278 | 0.5038 | 0.5565 | 23.786 | 100.0% | 0.5565 |
| [PHerc0172_w056_000_square](figures/PHerc0172_w056_000_square.png) | 0.7061 | 0.5650 | 0.5741 | 23.205 | 100.0% | 0.5741 |
| [PHerc0172_w068_000_square](figures/PHerc0172_w068_000_square.png) | 0.4394 | 0.5305 | 0.8010 | 16.637 | 100.0% | 0.8010 |
| [PHerc0172_w080_000_square](figures/PHerc0172_w080_000_square.png) | 0.6237 | 0.5774 | 0.7153 | 20.004 | 100.0% | 0.7153 |
| [PHerc0172_w092_000_square](figures/PHerc0172_w092_000_square.png) | 0.3476 | 0.5136 | 0.6780 | 18.346 | 100.0% | 0.6780 |
| [PHerc1667_w029_000_square](figures/PHerc1667_w029_000_square.png) | 0.3221 | 0.3231 | 0.3290 | 33.535 | 100.0% | 0.3290 |
| [PHerc1667_w032_000_square](figures/PHerc1667_w032_000_square.png) | 0.4143 | 0.4070 | 0.4029 | 29.147 | 100.0% | 0.4029 |
| [PHerc1667_w035_000_square](figures/PHerc1667_w035_000_square.png) | 0.3866 | 0.4449 | 0.4807 | 27.905 | 100.0% | 0.4807 |
| [PHerc1667_w038_000_square](figures/PHerc1667_w038_000_square.png) | n/a | n/a | n/a | n/a | 0.0% | n/a |

### Panels

| Method | Cases | NCC ↑ | MAE ↓ |
|:--|--:|--:|--:|
| `plate` | 3 | 0.2916 | 32.808 |
| `elastic` | 3 | 0.2379 | 34.542 |
| `mid_elastic` | 3 | 0.1398 | 37.287 |
| `guided` | 3 | 0.3274 | 31.703 |
| `half` | 3 | 0.2468 | 34.651 |

| Case (figure) | Elastic midpoint NCC | 50:50 NCC | Proposed NCC | Proposed MAE | Nonzero ref. | Proposed NCC on nonzero ref. |
|:--|--:|--:|--:|--:|--:|--:|
| [PHerc0139_w042_003_panel](figures/PHerc0139_w042_003_panel.png) | 0.0786 | 0.2364 | 0.5162 | 21.955 | 100.0% | 0.5162 |
| [PHerc0172_w080_003_panel](figures/PHerc0172_w080_003_panel.png) | 0.1261 | 0.3594 | 0.2724 | 33.471 | 100.0% | 0.2724 |
| [PHerc1667_w035_003_panel](figures/PHerc1667_w035_003_panel.png) | 0.2147 | 0.1446 | 0.1937 | 39.684 | 100.0% | 0.1937 |

One of 12 planned squares (PHerc1667 w038, index 000) had no reference signal at any sample. It remains in the figure set and geometry analysis; it contributes to neither CT mean. All 11 usable squares and all three panels are included. Against the matched midpoint the guided NCC is higher on nine squares and lower on two. Against the 50:50 blend it is higher on ten and lower on one.

The nonzero-reference sensitivity check retains UV sites where at least one of the five reference samples is positive; a masked scan can otherwise reward an agreement on zero. This restriction was added after the downloader encountered absent chunks on PHerc1667. See [data provenance](../DATA.md).

**Supplement only:** the [next w038 square](figures/PHerc1667_w038_005_square.png) in the same draw (index 005) was added after the missing signal was discovered. Its elastic midpoint and guided NCCs are 0.5474 and 0.5450. This case does not replace the missing observation in the means.

## Crossings and final review eligibility

A face counts if either triangle has a strict edge-through-interior crossing with a neighboring guide under any of the four diagonal combinations. Coplanar contacts, grazing and self-intersections are outside this test. The comparison favors methods that use these guides and does not establish sheet identity.

### Large openings

Total masked area on the reference mesh: **64.96 cm²**. This is coverage of the evaluation, not newly unwrapped area.

| Geometry | Cases with a crossing | Affected quads | Unchecked |
|:--|--:|--:|--:|
| `original` | 283/540 | 23,114/271,440 | 0 |
| `plate` | 411/540 | 27,112/271,440 | 0 |
| `elastic` | 378/540 | 25,397/271,440 | 0 |
| `mid_elastic` | 293/540 | 15,436/271,440 | 0 |
| `half` | 316/540 | 18,642/271,440 | 0 |
| `guided` | 299/540 | 19,203/271,440 | 0 |

The initial geometric screen allowed 283/540. With the additional veto, **233/540** remain for human review. On that subset, mean absolute normal error is 19.47 µm; 1,627/105,253 sites still exceed 100 µm, spread over 51 cases. This is a selected subset.

### Sensitivity to pre-existing crossings

This retrospective stratification uses the hidden geometry. It cannot be a deployment filter.

| Original vs guides | Cases | Eligible | Elastic N | Midpoint elastic N | Guided N |
|:--|--:|--:|--:|--:|--:|
| No detected crossing | 257 | 229 | 30.48 | 23.93 | 21.66 |
| Detected crossing | 283 | 4 | 43.83 | 47.22 | 36.58 |

The guided fit has lower mean normal error in both strata, but the unfiltered elastic midpoint intersects fewer guide quads overall. Neither the optimization nor a good average distance guarantees correct winding order.

### Small openings

Total masked area on the reference mesh: **2.33 cm²**. This is coverage of the evaluation, not newly unwrapped area.

| Geometry | Cases with a crossing | Affected quads | Unchecked |
|:--|--:|--:|--:|
| `original` | 68/180 | 1,219/11,520 | 0 |
| `plate` | 70/180 | 1,157/11,520 | 0 |
| `elastic` | 68/180 | 1,181/11,520 | 0 |
| `mid_elastic` | 68/180 | 1,029/11,520 | 0 |
| `half` | 68/180 | 1,089/11,520 | 0 |
| `guided` | 68/180 | 1,136/11,520 | 0 |

The initial geometric screen allowed 111/180. With the additional veto, **106/180** remain for human review. On that subset, mean absolute normal error is 9.48 µm; 7/5,194 sites still exceed 100 µm, spread over 2 cases. This is a selected subset.

### One-sided panels

Total masked area on the reference mesh: **10.78 cm²**. This is coverage of the evaluation, not newly unwrapped area.

| Geometry | Cases with a crossing | Affected quads | Unchecked |
|:--|--:|--:|--:|
| `original` | 83/180 | 4,125/43,200 | 0 |
| `plate` | 171/180 | 6,368/43,200 | 0 |
| `elastic` | 171/180 | 6,640/43,200 | 0 |
| `mid_elastic` | 103/180 | 3,279/43,200 | 0 |
| `half` | 153/180 | 5,289/43,200 | 0 |
| `guided` | 118/180 | 4,191/43,200 | 0 |

The initial geometric screen allowed 71/180. With the additional veto, **60/180** remain for human review. On that subset, mean absolute normal error is 28.62 µm; 547/15,000 sites still exceed 100 µm, spread over 20 cases. This is a selected subset.

## Mixing the controls

A retrospective check of whether simply averaging the two elastic controls explains the gain. For each opening combine XYZ of the guide-free fit with the elastic midpoint using the same constant weight. The development-only weight on the midpoint is 0.64643, minimizing equal-hole normal MAE on 72 large openings via a weighted median. The other mixture has fixed weight 0.5. Neither uses rim correction. Neither coefficient was selected on the test set. The interval follows the original paired-turn procedure.

| Control | Mean N (µm) | Mean XYZ (µm) | Guided gain (µm) | 95% interval | Better / tied / worse for guided |
|:--|--:|--:|--:|--:|--:|
| `half` | 32.55 | 36.29 | 3.07 | [2.07, 4.06] | 371 / 1 / 168 |
| `blend` | 32.72 | 36.46 | 3.24 | [1.97, 4.81] | 371 / 1 / 168 |

Five largest losses against the 50:50 blend, all included in the scores:

| Case | 50:50 N (µm) | Guided N (µm) | Initial decision |
|:--|--:|--:|:--|
| `PHerc1667_w038_060_square` | 76.73 | 140.18 | distortion or fold; weak or conflicting adjacent turns; possible crossing |
| `PHerc0172_w080_032_oblique` | 90.79 | 122.71 | distortion or fold; weak or conflicting adjacent turns; possible crossing |
| `PHerc0139_w055_042_oblique` | 137.90 | 169.48 | distortion or fold; weak or conflicting adjacent turns; possible crossing |
| `PHerc1667_w038_031_strip` | 51.67 | 79.06 | weak or conflicting adjacent turns; possible crossing |
| `PHerc1667_w038_020_square` | 51.65 | 75.48 | weak or conflicting adjacent turns; possible crossing |

## Existing holes on the native targets

The [complete survey](existing_holes.csv) found three existing enclosed gaps among the 12 target files. PHerc0139 w055 (4 sites) and PHerc1667 w032 (130 sites) failed the geometric screen. PHerc0172 w068 had [one absent point](figures/existing.png). It passed the review checks, but its position is unknown and the plate is only 0.14 µm away. The deliberate masking experiment cannot be taken as a measured improvement on naturally occurring openings.

## Existing order conflicts on development turns

No hidden reference. The affected-quad count uses the same guides as the repair and is only a consistency check. The cases were selected for disagreement. Every proposed change could put the chart on the wrong layer.

| Case | Published | Thin plate | Elastic midpoint | Guided | Review |
|:--|--:|--:|--:|--:|:--|
| [PHerc0139_w036_000_conflict](figures/PHerc0139_w036_000_conflict.png) | 70 | 49 | 33 | 44 | hold |
| [PHerc0139_w048_001_conflict](figures/PHerc0139_w048_001_conflict.png) | 199 | 113 | 11 | 54 | hold |
| [PHerc0139_w048_002_conflict](figures/PHerc0139_w048_002_conflict.png) | 62 | 30 | 0 | 0 | inspect |

The second w048 example (Z=4718) passes the triangle check but can still move to a different bright sheet. A local chart can be internally consistent while a guide is wrong. Do not accept a proposal solely because the script will write it.

## Native-resolution stress test

After the main evaluation, 25 more 39 × 39 omissions per PHerc1667 target were sampled outside every primary window. The target and both guides retain the native 20-voxel (47.98 µm) pitch; openings are about 1.87 mm across. These are the same turns and a different physical scale. They are not an additional blind scroll.

| Method | Mean N (µm) | Mean XYZ (µm) | >100 µm |
|:--|--:|--:|--:|
| `plate` | 26.88 | 30.63 | 7,422/152,100 |
| `elastic` | 24.62 | 27.16 | 6,025/152,100 |
| `midpoint` | 71.47 | 75.04 | 35,334/152,100 |
| `offset` | 39.50 | 43.10 | 13,763/152,100 |
| `mid_elastic` | 29.02 | 31.57 | 8,141/152,100 |
| `guided` | 25.35 | 27.86 | 6,579/152,100 |

The guide-free elastic model wins on this native-pitch test. Of 100 cases, 12 guided, 16 guide-free elastic and 12 midpoint fits did not converge; all estimates are included. Prefer the coarser physical regime used by the primary experiment.

The area estimate apportions each reference quad's area equally to its four corners, using the NW–SE diagonal. Unobserved quads beyond the free edge of a panel are omitted.
