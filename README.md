# Second Look · repairing a scroll between two traced turns

When a trace jumps to the next sheet, where should the missing section go? **Second Look** measures how far the midpoint between neighbouring turns misses the intact rim. It carries that signed offset across the opening, then fits the surface while preserving local spacing along both axes and diagonals. The CPU tool writes a separate TIFXYZ proposal, checks for collisions and shows the change against registered CT.

**[Inspect a real layer conflict offline](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w048.html)** · [Try a real gap](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0172-w070.html) · [Run on your charts](USAGE.md) · [Method](repair/METHOD.md) · [Results and failures](#evidence)

On **540 large masked openings** in three scrolls, mean absolute normal error was **29.48 µm**. The same solver without rim correction scored 36.13 µm. A stronger follow-up blend scored 32.55 µm. These are comparisons against existing traces. **Every proposed repair needs human inspection.**

![Three scrolls: surface-aligned CT with matched XY sections and mean normal errors for the first scheduled square on each specimen](overview.png)

*First scheduled square on each specimen. The midpoint wins on w056 and the blend wins on w029. The summary above the images includes all 540 large openings, including holds. [Full-resolution plates and CT scores](repair/results/additional.md) · [Rebuild this figure](overview.py).*

## Try it on real data

Save a linked HTML file and open it locally. Each contains 17 native XY slices, with a shared contrast window and zoom. **← →** changes depth, **H** hides overlays and **G** toggles the adjacent turns when present. [Walk through a real conflict and a failure](USAGE.md#review-two-cases-without-installing-anything), measure to another slice, then [save and reopen an XYZ observation](USAGE.md#measure-and-revisit-a-point). No network connection is required.

| Example | What to look for |
|---|---|
| [PHerc0139 w048 · existing conflict](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w048.html) | The original and w047 cross. At right the proposed trace clears both guides. Either original chart could be wrong. |
| [PHerc0172 w070 · four absent sites](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0172-w070.html) | A genuine opening between w069 and w071. Compare the blank part of the original mask with a CT-assisted proposal. |
| [PHerc0139 w026 · concealed square](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w026.html) | Compare two geometric fits to the 529 withheld positions. CT was used for display only. |
| [PHerc0139 w039 · concealed edge](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w039.html) | Four measured rows, eight hidden. See the geometry and CT fits against the hidden trace, with error by row. |
| [PHerc0139 w055 · a failure that passed](https://github.com/MarxistZ/papyrus-second-look/raw/refs/heads/main/PHerc0139-w055.html) | Click **Locate largest error**. Despite clear collision checks, 122 of 341 hidden sites differ from the reference by over 100 µm. |

![The same raw XY slice through a layer conflict before and after refitting, with both adjacent guide turns visible](inspection.png)

To reproduce the first row, use Python 3.12, `make` and a C++20 compiler with `__int128`. From a fresh virtual environment at the repository root:

```sh
python -m pip install -r repair/requirements.txt zarr==3.1.5
make -C coverage CXX=c++
python conflict_demo.py --fetch
```

This downloads **16.4 MB** of pinned public data. Open `conflict-example/PHerc0139-w048.html`. Of three development conflicts, two remain held. On the third, guide intersections fell from 62 affected quads to zero out of 400. The elastic midpoint cleared this region too. In a [broader test of 46 conflicts](evidence/CONFLICTS.md) only three produced review copies. There is no known correct trace in these conflicts.

For the real gap use `python gap_demo.py --fetch` (39 MB). For the edge comparison use `python edge_demo.py --fetch` (49 MB). Repeat offline by omitting `--fetch` and choosing a fresh `--out` path. See [usage and input checks](USAGE.md) for `--box`, `--refit`, `--conflict`, `--edge` and the optional CT step.

## Evidence

**Enclosed openings.** The [original study](repair/README.md) evaluated 900 non-overlapping windows. The 540 large openings hid 246,060 vertices covering 64.96 cm² of **existing** charts. Rim correction reduced mean normal error by 18.4% against the matched elastic midpoint and 9.4% against the later blend. CT render correlation averaged 0.562 versus 0.464 for the blend over 11 measurable scheduled squares; a twelfth lacked signal. On small holes a [curvature control](controls/README.md) won, and at native fine pitch on PHerc1667 guide-free elasticity won.

**Direct comparison with VC inpainting.** The [upstream C++ kernel with default Ceres settings](native/README.md) filled all 540 large openings. Its mean normal error was 65.75 µm. Second Look had lower error in 518 cases and higher error in 22. **Inputs differ:** the kernel sees only the masked target; Second Look also sees both adjacent turns. All 105 iteration-limit results are included. [Per-turn scores, losses and CT sections](native/results/summary.md).

**Optional CT step.** In a [four-direction test](scanfit/directions/README.md) on 36 separate edges, adding CT reduced mean normal error from 40.33 to 35.89 µm. The midpoint with the same CT step scored 45.78 µm, but had fewer guide-crossing quads (260 versus 550). In the earlier [28-edge comparison](controls/README.md#2-follow-up-ct-controls) the midpoint with CT slightly outperformed the rim with CT on common support. [All CT results](scanfit/README.md) · [Successes and failures](scanfit/PLATES.md).

**Real openings.** A [survey of published boundaries](scanfit/NATURAL.md) caught proposals that crossed a distant part of their own target chart. The exporter now checks the supplied target as well as both guides. After [additional CT acquisition](scanfit/REAL_EXTRA.md), 24 of 31 overlapping, geometry-selected edge placements and two small interior gaps yielded review candidates. The others lacked signal or crossed a guide after adjustment. There is no hidden reference at these positions.

**How to interpret a decision.** In `inspect_gap.py`, `HOLD` writes a report only. `REVIEW` also writes a new chart and a [sparse map of changed voxels](coverage/README.md). Of the 233 large gaps that passed the original checks, [the current exporter held one more](evidence/README.md#replaying-the-current-exporter) for crossing the target. **51 of the 232 remaining proposals** still had a normal error over 100 µm at one or more sites. The optional [inspection order](triage/README.md) caught 31 of those 51 within the first 60 slots, versus 28 for the best simple cue. It cannot approve a patch. CT, panel and measured-region refits are unranked.

## Verification

```sh
python check_refinement.py
python check_pipeline.py --cache conflict-cache
python repair/tests.py --cache conflict-cache
python evidence/test_export.py
python evidence/compare_runs.py
python triage/study.py
python triage/block/check.py
python native/tests.py
python native/report.py --check
python scanfit/direction_report.py
python scanfit/real_extra.py --check
make -C coverage test CXX=c++
```

These checks use the setup and `conflict_demo.py --fetch` above. [Original 900-case protocol](repair/PROTOCOL.md) · [Full reproduction](repair/REPRODUCE.md) · [macOS and Linux comparison](evidence/linux-arm64/README.md) · [Independent numerical replay](evidence/README.md) · [Four-direction audit](evidence/DIRECTION_AUDIT.md) · [Offline viewer tests](check_viewers.cjs). The experiments measure trace agreement and geometric consistency. They do not establish new readable text, recovered area, community adoption or time saved.

## Credit and scope

AI coding assistants contributed to design, implementation, experiments, verification and writing. This is an independent research prototype. It has no official affiliation or endorsement.

Original software and documentation: [MIT](LICENSE). CT excerpts, derived images, measurements, predictions and fitted parameters retain the [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) data terms. The [viewer template](stack.html) contains no scan samples. Full scans, original meshes and external comparison kernels are not bundled.

Data: Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge. [Source](https://scrollprize.org/data) · [Provenance and changes](repair/DATA.md) · [Coverage inputs](coverage/samples.json). Changes include masking, cropping, fitting, resampling, contrast adjustment, overlays and statistical analysis for noncommercial research.
