# Data, reuse and provenance

This is a local research package for the Vesuvius Challenge. It contains original Python code, measurements and derived comparison images. It does not bundle raw input scans, original meshes, trained weights or ink labels. The command-line example recreates a local TIFXYZ file from public inputs.

## Inputs

Source: the [Vesuvius Challenge data portal](https://scrollprize.org/data), [sample catalog](https://scrollprize.org/data_browser) and [public open-data bucket](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/index.html), consulted 29 December 2026. The sample index version observed was last modified 23 December. `scans.json` contains the exact S3 object prefixes. Prepend `https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/` to a key to get the read-only HTTPS URL. `sha256.json` records content digests. We used the regular `um.tifxyz` paths, without the `-t2` suffix.

| Sample | Registered volume | Voxel pitch | Test targets | Guide turns | CT used for figures |
|---|---|---:|---|---|---|
| [PHerc0139](https://scrollprize.org/data_browser/PHerc0139) | `20250728140407` | 9.362 µm | 026, 032, 042, 055 | each target ±1 | L0 |
| [PHerc0172](https://scrollprize.org/data_browser/PHerc0172) | `20241024131839` | 7.910 µm | 056, 068, 080, 092 | each target ±1 | L0 |
| [PHerc1667](https://scrollprize.org/data_browser/PHerc1667) | `20251217075048` | 2.399 µm | 029, 032, 035, 038 | each target ±1 | L2, 9.596 µm |

Development used PHerc0139 turns 035–037 and 047–049. The other 36 charts comprise 12 disjoint target/guide triplets. We used no projection data or legacy data requiring registration. The CT transforms above are simple pyramid scales in ZYX, while chart coordinates are XYZ in level-zero voxels. PHerc1667 geometry at stride three samples the original mesh nodes directly. A supplementary experiment uses the native 20-voxel step. The traces can have shared ancestry across turns and resolutions. We do not assume that every vertex is an independent observation.

The chosen CT levels are Zarr v2, C order, dtype `|u1`, uncompressed, 128 × 128 × 128 voxels per chunk, slash-separated keys. Only the chunks required for the fixed comparisons are requested. As specified by the [PHerc1667 L2 metadata](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1667/volumes/20251217075048-2.399um-0.2m-78keV-masked.zarr/2/.zarray), an absent chunk has `fill_value=0`. The downloader only materializes such a chunk on that level after a 404 **and** a confirming S3 list request. It never substitutes zeros for a failed transfer. The CT table records nonzero reference pixel counts and correlation restricted to those pixels to reveal masked areas.

The release index covers 168 mesh files and 914 distinct CT keys across the principal and supplemental figures. Of these CT keys 21 encode absent, zero-filled regions in the PHerc1667 masked level; 893 have real objects in the bucket. Crops from nearby windings can share CT chunks. These are visualization inputs only. The numerical fit and the 900-case geometry benchmark do not read the scan.

## Attribution and conditions

All three selected volume entries in the open-data catalog carry [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/); see also the [bucket license](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt). Credit the Vesuvius Challenge and its scanning and segmentation contributors. The comparison figures are modified views of the data: we masked and interpolated chart coordinates, resampled CT along surfaces and at fixed Z, adjusted display contrast, and drew annotations and error maps. Keep these data-derived materials separate from any permissive code license, retain attribution, and respect the noncommercial-use restriction. No endorsement is implied.

**Dataset citation:** Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge. See [citation guidance](https://scrollprize.org/data#how-to-cite).

**Historical provenance:** Some published PHerc1667 surfaces may incorporate earlier EduceLab-Scrolls tracing. We used the 2025 2.399 µm release, not the pre-2025 DLS CT. For context and attribution of possible inherited geometry: Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT*. [doi:10.48550/arXiv.2304.02084](https://doi.org/10.48550/arXiv.2304.02084). EduceLab-Scrolls is copyrighted by EduceLab/The University of Kentucky.

This experiment is about mesh completion. No network is trained, no ink is inferred, and none of the 13 volumes in the December list of 2027 Grand Prize scrolls is used. Do not construe a geometric correction as a textual discovery.
