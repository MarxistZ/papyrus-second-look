# A single CT block was a poor way to order repairs

The [w055 failure](../../evidence/README.md#when-a-review-copy-is-wrong) crosses a dark interval in a CT slice. Could one small scan read per proposed repair flag such cases cheaply? On the **232 exported large openings**, the intensity cue found **10 of 51** serious discrepancies in the first 60 inspection slots. The previous geometry-based order found **31**. Averaging their ranks also hurt, reducing the count to **23**. This cue does not enter the exporter or the inspection queue.

| Scroll | Copies | With a site >100 µm | Slots | Iterations | Held-out model | One CT block | Average rank |
|---|---:|---:|---:|---:|---:|---:|---:|
| PHerc0139 · development | 66 | 19 | 17 | 9 | 11 | 5 | 8 |
| PHerc0172 | 125 | 10 | 32 | 8 | 10 | 1 | 6 |
| PHerc1667 | 41 | 22 | 11 | 11 | 10 | 4 | 9 |
| PHerc0172 and PHerc1667 | 166 | 32 | 43 | 19 | 20 | 5 | 15 |
| All three | 232 | 51 | 60 | 28 | 31 | 10 | 23 |

The last four columns count cases found within the same budget: one quarter of each scroll's review copies, rounded up. Across all three, the averaged order added five cases and lost thirteen relative to the held-out model. [Every score and rank](scores.csv) · [Print the gained and missed cases](check.py).

## How the comparison worked

We had seen the earlier outcomes and the w055 image when we wrote the [local plan](PLAN.md). PHerc0139 motivated the test. All three specimens had been studied before. This retrospective comparison uses the original [out-of-fold predictions](../out_of_fold.csv), restricted to the [current offers](../../evidence/exports.csv). A serious discrepancy means at least one hidden vertex differs by more than 100 µm along the recorded normal. The reference can itself be wrong.

We repeated the masked geometry fit, checked the entire proposed float32 chart against its recorded digest and selected a single 128³ CT block for each copy. We chose the block containing the most predicted sites with a complete 3×3×3 voxel neighbourhood. The site intensity was the median of its 27 voxels. Each intensity received a midrank relative to all nonzero voxels in that block. We ranked copies by ascending lower quartile of their site ranks. The combined order used the average of the model and CT ranks, with no retraining. [Implementation](block.py) · [Fixed schedule](schedule.csv) · [Block coordinates](chunks.json).

The selected blocks covered **12,295 of 104,912** estimated sites (11.7%). Each had 36–104 usable sites. All blocks had some signal, so none triggered the missing-signal rule. A separate implementation using explicit neighbourhoods, sorting and rank lookups reproduced all 928 positions across the four orderings and all 232 cues to within 5 × 10⁻⁹ at the saved precision.

- On w055 the chosen block was ZYX `(54, 20, 32)`. It sampled 55 of 341 sites and missed the region shown in the viewer. The CT cue placed that strip 26th, outside the 17 slots. The model placed it third.
- The CT cue put `PHerc1667_w038_061_strip` first on its scroll, even though it had no site above 100 µm. Its chosen block had 1,307,277 zero voxels out of 2,097,152. Its lower quartile was zero. Local darkness alone cannot distinguish a masked scan, a gap in material and a misplaced surface.

## Reproduce

Use the [Python setup](../../USAGE.md#setup) and one CPU thread. The table check works without meshes or scans. For a full replay supply the test meshes in `cache` and use an empty, separate `block-cache` for the CT study. Choose a new output file for every run.

```sh
python -B triage/block/check.py
python -B repair/download.py --split test --cache cache
python -B triage/block/replay.py --old-cache cache --ct-cache block-cache --fetch --out block-first.csv
python -B triage/block/replay.py --old-cache cache --ct-cache block-cache --out block-offline.csv
```

The [replay](replay.py) uses PHerc0139 and PHerc0172 level 0 and PHerc1667 level 2. The 232 distinct raw blocks total 464 MiB (486,539,264 bytes). During acquisition we [reused 12 verified blocks](reuse.json) and fetched 220 more (440 MiB). No sparse fill was needed. A fresh replay checks each input against the [SHA-256 inventory](scan-sha256.json). `--plan --old-cache cache --out new-directory` regenerates the schedule without any CT reads. No scan block or mesh is bundled here.

Vesuvius Challenge, *CT Scans of Herculaneum Papyri*, Angelotti et al. · [Full citation, provenance and changes](../../repair/DATA.md) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Derived results include coordinate masking, estimation, CT sampling and ranking. Original software and documentation: [MIT](../../LICENSE). AI coding assistance was used.
