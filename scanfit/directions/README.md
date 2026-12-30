# Four directions: paired results

[Plan](../DIRECTIONS.md) · [Locations](windows.json) · [Scores](scores.csv) · [Method and limitations](../README.md) · [Rebuild](../direction_report.py)

Every window is included. Each contributes its own mean absolute normal and Euclidean (XYZ) error in micrometres, with equal weight across windows. **>100** counts individual sites by normal error. **Flips** counts reversed triangle orientations against the released trace. **AC / BD** count proposed quads pierced by either guide when using a matching diagonal. **Any / all** count affected quads under at least one / every combination of diagonals. Unconverged refers to the starting geometry optimizer.

The second table for each task gives normal errors. Wins count strictly lower error for **Rim + CT**. The review count uses the two original guide-based checks in the plan. The later same-chart veto on real missing regions is separate. Comparators are scored on the same cases without screening. The reviewable subset is selected using the rim method's results, so use the full set for method comparisons.

## Open edges

**36 windows · 6,048 hidden sites.** Initial vetoes: 17. Vetoes when checking the adjusted surface alone: 16. Held at either stage: 17.

| Start and input | Normal | XYZ | >100 | Flips | AC | BD | Any / all | Touched | Cases crossing | Unconverged |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Elastic | 85.690 | 94.846 | 1563 | 40 | 652 | 642 | 663 / 632 | 5760 | 30 | 0 |
| Elastic + CT | 78.197 | 87.141 | 1392 | 44 | 636 | 640 | 654 / 626 | 5760 | 27 | 0 |
| Midpoint | 51.419 | 59.179 | 827 | 32 | 267 | 266 | 279 / 255 | 5760 | 14 | 0 |
| Midpoint + CT | 45.778 | 53.737 | 673 | 32 | 250 | 250 | 260 / 240 | 5760 | 12 | 0 |
| Rim | 40.333 | 47.852 | 590 | 32 | 515 | 509 | 532 / 495 | 5760 | 17 | 0 |
| Rim + CT | 35.894 | 43.540 | 522 | 32 | 532 | 537 | 550 / 519 | 5760 | 14 | 0 |

| Stratum | Cases | Rim | Rim + CT | Midpoint + CT | Elastic + CT | Wins vs rim | Wins vs midpoint + CT | Review |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| All | 36 | 40.33 | 35.89 | 45.78 | 78.20 | 29 | 27 | 19 |
| Both stages clear | 19 | 28.24 | 23.51 | 24.70 | 55.24 | 15 | 13 | 19 |
| PHerc0139 | 8 | 34.51 | 27.56 | 56.83 | 52.55 | 8 | 7 | 2 |
| PHerc0172 | 28 | 42.00 | 38.28 | 42.62 | 85.52 | 21 | 20 | 17 |
| Bottom | 9 | 49.31 | 45.69 | 63.47 | 82.36 | 7 | 8 | 2 |
| Top | 9 | 45.93 | 41.83 | 51.32 | 131.77 | 6 | 7 | 5 |
| Right | 9 | 33.75 | 27.86 | 31.03 | 58.09 | 9 | 6 | 7 |
| Left | 9 | 32.35 | 28.19 | 37.29 | 40.57 | 7 | 6 | 5 |
| PHerc0139 w045 | 4 | 29.68 | 23.22 | 64.01 | 59.29 | 4 | 4 | 0 |
| PHerc0139 w058 | 4 | 39.34 | 31.89 | 49.65 | 45.81 | 4 | 3 | 2 |
| PHerc0172 w053 | 4 | 32.76 | 28.33 | 38.58 | 96.93 | 4 | 2 | 2 |
| PHerc0172 w062 | 4 | 47.79 | 41.84 | 31.86 | 100.19 | 3 | 3 | 4 |
| PHerc0172 w065 | 4 | 22.15 | 17.69 | 31.69 | 56.64 | 3 | 3 | 3 |
| PHerc0172 w074 | 4 | 31.16 | 29.73 | 40.93 | 64.92 | 2 | 4 | 1 |
| PHerc0172 w077 | 4 | 71.72 | 67.38 | 81.94 | 141.23 | 3 | 4 | 1 |
| PHerc0172 w086 | 4 | 73.92 | 68.77 | 61.55 | 111.34 | 4 | 2 | 2 |
| PHerc0172 w089 | 4 | 14.48 | 14.20 | 11.79 | 27.42 | 2 | 2 | 4 |

Leaving out one turn at a time, the mean change from adding CT ranges from -4.96 to -4.06 µm. This is a sensitivity check.

- On the same 19 reviewable cases, **Rim**: normal 28.243 µm, XYZ 29.871 µm; 131 sites above 100 µm across 4 cases.
- On the same 19 reviewable cases, **Rim + CT**: normal 23.510 µm, XYZ 25.294 µm; 95 sites above 100 µm across 4 cases.
- Highest mean among those CT proposals: `PHerc0172_w062_002_right`, 99.05 µm; 58 of 168 above 100 µm.

Cases where CT increased the rim estimate's mean normal error:

- `PHerc0172_w062_001_top`: +2.63 µm (review).
- `PHerc0172_w065_001_top`: +0.26 µm (review).
- `PHerc0172_w074_000_bottom`: +0.48 µm (hold).
- `PHerc0172_w074_003_left`: +4.18 µm (hold).
- `PHerc0172_w077_000_bottom`: +7.21 µm (hold).
- `PHerc0172_w089_001_top`: +4.74 µm (review).
- `PHerc0172_w089_003_left`: +0.93 µm (review).

## Enclosed openings

**18 windows · 2,394 hidden sites.** Initial vetoes: 4. Vetoes when checking the adjusted surface alone: 4. Held at either stage: 4.

| Start and input | Normal | XYZ | >100 | Flips | AC | BD | Any / all | Touched | Cases crossing | Unconverged |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Elastic | 13.310 | 14.091 | 16 | 0 | 157 | 157 | 164 / 154 | 2880 | 4 | 0 |
| Elastic + CT | 10.878 | 11.771 | 12 | 0 | 190 | 189 | 196 / 183 | 2880 | 4 | 0 |
| Midpoint | 17.237 | 17.994 | 10 | 0 | 92 | 90 | 95 / 87 | 2880 | 4 | 0 |
| Midpoint + CT | 13.438 | 14.285 | 4 | 0 | 106 | 103 | 108 / 102 | 2880 | 4 | 0 |
| Rim | 12.925 | 13.683 | 11 | 0 | 179 | 178 | 191 / 173 | 2880 | 4 | 0 |
| Rim + CT | 10.293 | 11.175 | 8 | 0 | 181 | 181 | 187 / 176 | 2880 | 4 | 0 |

| Stratum | Cases | Rim | Rim + CT | Midpoint + CT | Elastic + CT | Wins vs rim | Wins vs midpoint + CT | Review |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| All | 18 | 12.92 | 10.29 | 13.44 | 10.88 | 15 | 13 | 14 |
| Both stages clear | 14 | 12.10 | 9.19 | 10.80 | 10.03 | 12 | 9 | 14 |
| PHerc0139 | 4 | 9.96 | 8.75 | 17.91 | 7.66 | 3 | 4 | 1 |
| PHerc0172 | 14 | 13.77 | 10.73 | 12.16 | 11.80 | 12 | 9 | 13 |
| Square | 9 | 14.16 | 10.36 | 13.94 | 11.90 | 9 | 8 | 8 |
| Strip | 9 | 11.69 | 10.22 | 12.93 | 9.85 | 6 | 5 | 6 |
| PHerc0139 w045 | 2 | 7.37 | 7.54 | 23.02 | 7.97 | 1 | 2 | 0 |
| PHerc0139 w058 | 2 | 12.55 | 9.96 | 12.80 | 7.36 | 2 | 2 | 1 |
| PHerc0172 w053 | 2 | 8.81 | 5.03 | 5.12 | 7.08 | 2 | 1 | 2 |
| PHerc0172 w062 | 2 | 24.80 | 20.92 | 21.99 | 21.21 | 1 | 1 | 2 |
| PHerc0172 w065 | 2 | 9.03 | 7.53 | 10.81 | 9.66 | 1 | 2 | 2 |
| PHerc0172 w074 | 2 | 9.06 | 5.75 | 11.04 | 8.29 | 2 | 2 | 2 |
| PHerc0172 w077 | 2 | 24.02 | 19.90 | 21.04 | 20.76 | 2 | 2 | 1 |
| PHerc0172 w086 | 2 | 12.51 | 9.44 | 8.51 | 8.99 | 2 | 0 | 2 |
| PHerc0172 w089 | 2 | 8.18 | 6.57 | 6.63 | 6.59 | 2 | 1 | 2 |

Leaving out one turn at a time, the mean change from adding CT ranges from -2.98 to -2.45 µm. This is a sensitivity check.

- On the same 14 reviewable cases, **Rim**: normal 12.105 µm, XYZ 12.501 µm; 9 sites above 100 µm across 1 case.
- On the same 14 reviewable cases, **Rim + CT**: normal 9.189 µm, XYZ 9.675 µm; 7 sites above 100 µm across 1 case.
- Highest mean among those CT proposals: `PHerc0172_w062_004_square`, 28.76 µm; 7 of 169 above 100 µm.

Cases where CT increased the rim estimate's mean normal error:

- `PHerc0139_w045_005_strip`: +0.52 µm (hold).
- `PHerc0172_w062_005_strip`: +0.29 µm (review).
- `PHerc0172_w065_005_strip`: +0.83 µm (review).

Source CSV SHA-256: `57167f718aa11841a8c096fe7d4d11e80cf966532a484a9b8c0d8cc9bf5123ec`.

Measured on Vesuvius Challenge data. Derived results: [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Attribution and changes](../../repair/DATA.md).
