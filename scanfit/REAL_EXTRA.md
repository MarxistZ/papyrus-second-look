# Additional CT at real chart openings

**Seven of 31 edge proposals were held.** Six had insufficient CT signal.
In the seventh, the CT adjustment took the proposed surface across a
neighbouring turn. The other 24 edges and two enclosed openings remain
**research proposals for human review only**. No reference coordinates
exist at the absent indices. We cannot tell whether these estimates follow
the right sheet.

The [earlier survey](NATURAL.md) found 34 edges with complete CT in its
original caches. All 34 were held. This appendix concerns **different
placements**: every originally selected edge and enclosed gap that passed
the geometry, guide and full target checks but lacked CT. The [local
plan](REAL_EXTRA_PLAN.md) also specified one overlapping start from the
supplement. We froze the [requests](real-extra/requests.json) before
acquisition. The previous decisions stand.

| Cohort | Starts | Complete CT | Insufficient signal | New guide crossing | Target crossing at either stage | Review only |
|---|---:|---:|---:|---:|---:|---:|
| PHerc0172 edges | 2 | 2 | 0 | 0 | 0 | 2 |
| PHerc1667 edges, native pitch | 29 | 29 | 6 | 1 | 0 | 22 |
| PHerc0172 enclosed gaps | 2 | 2 | 0 | 0 | 0 | 2 |
| PHerc0172 supplementary overlap | 1 | 1 | 0 | 0 | 0 | 1 |

The 31 original edge starts span 20 contiguous runs. The 24 reviewable
starts come from 15 runs. Counting shared chart indices once gives 3,856
distinct absent indices across the 31 panels. The supplement adds none.
The 34 placements in this follow-up all have complete CT. Seven were held
and 27 remain for inspection, including the supplementary overlap. The
counts describe a geometry-selected, overlapping sample.

## Four absent points on PHerc0172 w070

In the published 10 × 10 box starting at **(221, 38)**, native rows
**225–226** and columns **42–43** contain four `(-1,-1,-1)` entries.
The other 96 sites are measured. With w069 and w071 as guides, the CT
step moved the four estimates by a mean of **6.22 µm**, maximum **12.38 µm**.
Both stages kept the 96 anchors bitwise unchanged. The nine affected
quads had no detected strict crossings with the guides or the 443,320
intact quads of w070.

![PHerc0172 w070. The four missing vertices affect a square of nine cells. The same CT section at Z 9329 appears below each surface.](real-extra/w070.png)

The [w068 opening](real-extra/w068.png) is a single absent site at **(606,
638)**. Its displacement was **0.88 µm**, smaller than one CT voxel. Two
edge illustrations were also fixed before acquisition: [PHerc0172 w059,
(25, 452) up](real-extra/w059.png) and [PHerc1667 w012, (960, 753)
right](real-extra/w012.png). Their mean shifts were **8.26** and **5.58 µm**.
These are changes to estimates. The same CT informed the fit and the figures.

## Why seven edges were held

**A new crossing.** On PHerc1667 w033, rows 821–841 have four measured
columns at 1475–1478 and eight absent columns at 1479–1486. The locked
step moved the 168 estimates by a mean of 12.74 µm, maximum 23.87 µm.
The fraction outside the supported guide interval rose from 0 to 16/168
(9.52%), above the 1% limit. The strict triangle check separately flagged
**14 of 160** proposed quads against **w034**, up from zero. A direct
enumeration of overlapping boxes found [26 intersecting cell pairs](real-extra/guide-pairs.csv).
All four combinations of diagonals agreed on those pairs. Both stages
remained clear of w032 and the measured w033 target.

![HOLD. Registered XY sections through the new w034 guide crossing. Each row repeats one scan slice before and after adding the two mesh traces.](real-extra/guide-crossing.png)

We added this illustration after finding the only new crossing. It shows
the first, middle and last of 13 integer level-2 sections
with crossings (Z 5033–5045), centred on the intersections. White marks the
measured guide. The rings mark intersections in each section; the 3D count
above comes from the triangle tests. In the cell-pair table, local cell
`(i, j)` starts at native `(821 + j, 1475 + i)` on w033. All indices are
zero-based.

**Insufficient signal.** Three starts on w031, two on w033 and one on w037
had zero of 20,544 profile edges above the evidence threshold. The estimator
requires at least 30% and returned the original geometry for all six. The
[first hold in the planned ordering](real-extra/hold.png), w031 (192, 284),
illustrates how four present blocks can still supply too little local signal.
All three w031 requests used only present objects. The other three
zero-signal panels used at least one confirmed sparse fill each.

## Agreement between overlapping crops

The [pair table](real-extra/overlaps.csv) compares the two predicted XYZ
positions at each identical missing chart index. Of ten overlapping pairs
in the original sample, eight had two reviewable proposals. The CT step
reduced the mean separation for four pairs and increased it for four. Two
more pairs involve the supplement.

For example, the two w035 panels starting at **(1514, 1593)** and
**(1523, 1593)** share 96 missing indices. Both cleared every check. Their
post-CT estimates differ by **29.72 µm** at **(1523, 1604)**. In the first
panel, seven initial estimates also lay within one level-2 voxel of an
intact target face. Proximity is reported separately from strict crossing.
Agreement between crops cannot establish accuracy; do not merge these
alternative proposals.

## Checks, data and replay

* All panels use native stride one. The local rows point outward from
  four measured rows into eight absent rows; each row has 21 sites. The
  source charts already contain the gaps. No measured site was hidden.
  `natural.assess_group` repeats the unchanged geometry and [locked CT
  half-step](profile_flow.py), including cases without signal. Both stages
  must pass [review](../repair/review.py), scan bounds and strict intersections
  against both guides and every intact native target quad. These tests miss
  coplanar and grazing contacts. A second traversal without the spatial
  index checked the target counts for all 68 surfaces with the same triangle
  predicate. A CT proposal also needs signal and nonzero movement.
* [Summary](real-extra/summary.csv) · [all trials](real-extra/trials.csv) ·
  [record, views and checksums](real-extra/record.json). `original` denotes
  geometry, `local` the CT result. `actual_mean_um` and `actual_max_um`
  describe the applied half-step. The `shift` fields describe the bounded
  full step in scan-level voxels. Counts with `cross_any` refer to affected
  proposed quads. The `run` number is local to a scroll, turn and direction.
* 119 distinct raw 128³ blocks were required: 31 on PHerc0172 L0 and 88 on
  PHerc1667 L2. We reused six verified blocks and added **226 MiB** against
  a 650 MiB cap: 110 downloaded blocks (220 MiB) and three confirmed sparse
  fills (6 MiB). These totals exclude the two small metadata files and HTTP
  overhead. On acquisition we also checked all 112 object bodies against
  their single-part S3 ETags.
  The [SHA-256 manifest](real-extra/scan-sha256.json) includes both array
  descriptors. Each fill required a 404, a complete S3 prefix listing without
  the exact key, and verified metadata specifying zero fill. No missing
  transfer was treated as a scan value.
* Surface views sample CT at bilinearly interpolated XYZ. Blue-gray marks
  locations requiring an absent vertex. Local rows increase down the page.
  XY views use native quads split from upper left to lower right and the
  rounded median Z of the geometric proposal's absent sites. The crossing
  figure uses the sections described above. All views use only the
  corresponding fit blocks, rotated in plane for XY, with a shared linear
  1st–99th percentile window per figure (0–255 if flat).

From the repository root, use the [pinned Python environment](../repair/REPRODUCE.md)
with one CPU thread. The first check needs no scans. Replay reads 22 original
charts from the two survey caches. For chart-only setup, use the `test`
split of [download.py](../repair/download.py) for `cache` and the `mesh`
phase of [fresh_data.py](fresh_data.py) for `fresh-cache`.
`--fetch` on the replay only populates the separate
partial CT cache from verified local blocks or the [public bucket](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/).
Omit it to run offline. Use a fresh output directory each time.

```sh
python -B scanfit/real_extra.py --check
python -B scanfit/real_extra.py --original cache --followup fresh-cache --extra extra-ct --fetch --out first-run
python -B scanfit/real_extra.py --original cache --followup fresh-cache --extra extra-ct --out offline-run
python -B check_openings.py --original cache --followup fresh-cache --extra extra-ct
```

The last command also needs the [compiled coverage worker](../USAGE.md#setup).
It runs the user-facing exporter on all 34 placements, reads back the edits,
and checks that every hold produces only its JSON report. For a smaller trial,
`python gap_demo.py --fetch` reproduces w070 with a 39 MB cache.

The [replay](real_extra.py) verifies the selected IDs, keys, geometry requests,
anchors and input digests. Missing or changed inputs stop the run. Each
`extra-ct/ct/<scroll>/<level>` is **partial**. Use a reader that rejects
absent files. No raw blocks, source charts, fitted surfaces or labels are
included in this appendix.

## Credit

Original code and documentation: [MIT](../LICENSE). CT, charts, measurements
and derived figures: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian
Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul
Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader,
C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum
Papyri*. Vesuvius Challenge. [Source](https://scrollprize.org/data) ·
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) ·
[Provenance and inherited geometry](../repair/DATA.md). Changes include
cropping, fitting, resampling, contrast adjustment, annotation and numerical
measurements for noncommercial research. No endorsement is implied.
