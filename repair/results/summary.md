# Complete held-out geometry results

All estimates are included, even if export is held or an optimizer stops at its iteration cap. Mean N and mean XYZ are equal-hole means in µm; p95 is the mean of the per-hole 95th percentiles of absolute normal error. The >100 column counts individual vertices. Flips counts crops with at least one reversed triangle relative to the released chart, testing both quad diagonals.

Risk checks here are the original screen fixed before evaluation. The command-line exporter also vetoes explicit intersections with the guides. See [additional checks](additional.md) for final eligibility for review.

## Primary: large interior holes

540 cases, 246,060 withheld vertices.

| Method | Mean N | Mean XYZ | p95 N | >100 µm | Rate | Flips |
|:--|--:|--:|--:|--:|--:|--:|
| `hermite` | 53.80 | 62.74 | 157.21 | 42,735 | 17.37% | 21 |
| `plate` | 50.94 | 57.61 | 151.48 | 39,393 | 16.01% | 12 |
| `vc` | 65.39 | 74.33 | 188.29 | 53,753 | 21.85% | 19 |
| `elastic` | 37.48 | 41.41 | 113.19 | 22,501 | 9.14% | 19 |
| `midpoint` | 63.61 | 70.92 | 153.30 | 44,330 | 18.02% | 65 |
| `offset` | 38.17 | 45.67 | 105.82 | 21,276 | 8.65% | 31 |
| `mid_elastic` | 36.13 | 39.99 | 99.06 | 17,935 | 7.29% | 19 |
| `guided` | 29.48 | 33.26 | 86.84 | 13,648 | 5.55% | 18 |

### Risk checks

- Review candidates: 283/540; mean N 19.90 µm; 2,131 of 128,903 vertices >100 µm; 71 cases with at least one such error.
- Held back: 257/540; mean N 40.03 µm; 11,517 of 117,157 vertices >100 µm; 168 cases with at least one such error.

## Small interior holes

180 cases, 8,820 withheld vertices.

| Method | Mean N | Mean XYZ | p95 N | >100 µm | Rate | Flips |
|:--|--:|--:|--:|--:|--:|--:|
| `hermite` | 12.96 | 14.30 | 29.99 | 30 | 0.34% | 0 |
| `plate` | 12.18 | 13.12 | 30.42 | 32 | 0.36% | 0 |
| `vc` | 21.86 | 23.07 | 51.39 | 189 | 2.14% | 0 |
| `elastic` | 10.51 | 11.11 | 26.35 | 27 | 0.31% | 0 |
| `midpoint` | 68.08 | 68.88 | 117.92 | 1,811 | 20.53% | 2 |
| `offset` | 22.67 | 23.51 | 50.12 | 293 | 3.32% | 2 |
| `mid_elastic` | 13.98 | 14.58 | 32.80 | 33 | 0.37% | 0 |
| `guided` | 10.42 | 11.02 | 25.77 | 26 | 0.29% | 0 |

### Risk checks

- Review candidates: 111/180; mean N 9.83 µm; 9 of 5,439 vertices >100 µm; 3 cases with at least one such error.
- Held back: 69/180; mean N 11.37 µm; 17 of 3,381 vertices >100 µm; 3 cases with at least one such error.

## One-sided panels

180 cases, 45,000 withheld vertices.

| Method | Mean N | Mean XYZ | p95 N | >100 µm | Rate | Flips |
|:--|--:|--:|--:|--:|--:|--:|
| `plate` | 159.40 | 190.60 | 405.12 | 20,995 | 46.66% | 13 |
| `elastic` | 155.02 | 181.52 | 399.88 | 20,591 | 45.76% | 17 |
| `midpoint` | 105.04 | 145.29 | 289.15 | 12,254 | 27.23% | 65 |
| `offset` | 95.70 | 127.59 | 275.39 | 11,085 | 24.63% | 52 |
| `mid_elastic` | 72.30 | 90.93 | 184.12 | 9,162 | 20.36% | 7 |
| `guided` | 65.91 | 84.06 | 175.36 | 8,321 | 18.49% | 7 |

### Risk checks

- Review candidates: 71/180; mean N 32.85 µm; 1,027 of 17,750 vertices >100 µm; 29 cases with at least one such error.
- Held back: 109/180; mean N 87.45 µm; 7,294 of 27,250 vertices >100 µm; 97 cases with at least one such error.

## Paired changes on the primary pool

Positive Δ favors the rim correction. Descriptive 95% percentiles from 20,000 paired resamples of four target turns within each of the three fixed specimens. No adjustment for selecting the best observed alternative. Wins and losses compare unrounded per-case means as stored to eight decimal places.

| Against | Δ µm | 95% interval | Relative gain | Wins / ties / losses |
|:--|--:|--:|--:|--:|
| `hermite` | 24.33 | [21.12, 27.48] | 45.2% | 462 / 0 / 78 |
| `plate` | 21.46 | [18.01, 24.90] | 42.1% | 455 / 0 / 85 |
| `vc` | 35.91 | [31.52, 40.05] | 54.9% | 518 / 0 / 22 |
| `elastic` | 8.00 | [6.18, 9.84] | 21.4% | 432 / 1 / 107 |
| `midpoint` | 34.13 | [27.74, 41.11] | 53.7% | 517 / 0 / 23 |
| `offset` | 8.70 | [6.68, 10.74] | 22.8% | 455 / 0 / 85 |
| `mid_elastic` | 6.66 | [4.02, 9.96] | 18.4% | 408 / 1 / 131 |

## Breakdown: mean normal error (µm)

| Group | `hermite` | `plate` | `vc` | `elastic` | `midpoint` | `offset` | `mid_elastic` | `guided` |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| PHerc0139 | 55.27 | 52.72 | 66.50 | 36.17 | 57.90 | 33.10 | 34.53 | 26.09 |
| PHerc0172 | 40.34 | 37.32 | 51.50 | 26.58 | 41.25 | 22.21 | 26.40 | 19.00 |
| PHerc1667 | 65.80 | 62.77 | 78.16 | 49.69 | 91.67 | 59.20 | 47.48 | 43.34 |
| square | 58.34 | 57.40 | 73.51 | 41.56 | 64.34 | 40.92 | 39.04 | 32.38 |
| strip | 39.69 | 40.76 | 51.39 | 30.57 | 64.17 | 36.15 | 32.12 | 25.96 |
| oblique | 63.38 | 54.66 | 71.26 | 40.31 | 62.32 | 37.45 | 37.25 | 30.09 |
| PHerc0139 w026 | 50.02 | 48.38 | 62.73 | 34.43 | 53.83 | 32.44 | 29.67 | 24.71 |
| PHerc0139 w032 | 58.73 | 57.56 | 66.30 | 36.03 | 40.32 | 25.48 | 24.06 | 20.80 |
| PHerc0139 w042 | 49.35 | 46.53 | 52.15 | 30.93 | 86.38 | 38.06 | 49.99 | 27.10 |
| PHerc0139 w055 | 62.97 | 58.42 | 84.84 | 43.28 | 51.06 | 36.44 | 34.40 | 31.76 |
| PHerc0172 w056 | 43.73 | 41.87 | 47.33 | 27.42 | 31.43 | 19.79 | 18.79 | 16.24 |
| PHerc0172 w068 | 39.70 | 35.61 | 40.50 | 19.94 | 41.79 | 19.22 | 25.87 | 15.35 |
| PHerc0172 w080 | 43.87 | 40.64 | 71.95 | 36.06 | 60.02 | 32.23 | 42.07 | 30.33 |
| PHerc0172 w092 | 34.07 | 31.17 | 46.21 | 22.91 | 31.77 | 17.62 | 18.86 | 14.10 |
| PHerc1667 w029 | 65.93 | 61.81 | 71.74 | 46.48 | 89.99 | 55.79 | 47.11 | 42.24 |
| PHerc1667 w032 | 71.15 | 69.00 | 82.75 | 53.12 | 72.88 | 50.23 | 43.83 | 42.01 |
| PHerc1667 w035 | 56.89 | 54.98 | 72.82 | 38.97 | 86.58 | 51.27 | 38.79 | 33.21 |
| PHerc1667 w038 | 69.24 | 65.31 | 85.33 | 60.20 | 117.25 | 79.52 | 60.19 | 55.89 |

## Where it loses against `mid_elastic`

Five largest mean normal-error increases among all primary cases. The location is the upper-left corner of the window including its collar, on the evaluation grid.

| Case | Row, column | Baseline | Guided | Initial screen |
|:--|--:|--:|--:|:--|
| `PHerc0139_w055_042_oblique` | 19, 59 | 140.52 | 169.48 | distortion or fold; weak or conflicting adjacent turns; possible crossing |
| `PHerc1667_w032_027_oblique` | 396, 389 | 27.30 | 48.97 | weak or conflicting adjacent turns; possible crossing |
| `PHerc0139_w026_057_oblique` | 193, 197 | 24.39 | 43.98 | review |
| `PHerc0139_w055_051_strip` | 125, 379 | 18.22 | 35.55 | review |
| `PHerc1667_w032_041_strip` | 237, 121 | 35.99 | 48.26 | review |

## Solver status

- `guided`: 900/900 converged; 0 stopped without reporting convergence.
- `elastic`: 900/900 converged; 0 stopped without reporting convergence.
- `mid_elastic`: 900/900 converged; 0 stopped without reporting convergence.
- `vc`: 717/720 converged; 3 stopped without reporting convergence.
