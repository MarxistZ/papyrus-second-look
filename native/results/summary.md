# Direct InpaintSurface comparison

**540/540** planned holes scored, **246,060/246,060** vertices filled. All 256,320 measured float32 anchors were bit-preserved. No invalid fills or API exceptions. All estimates count, including review holds and iteration limits.

`villa` calls the pinned C++ kernel with its defaults. `vc` is the earlier Python loss approximation. `guided` uses two adjacent windings. Both comparators use the paired release scores. See [the approach and limitations](../README.md), [each C++ result](cases.csv) and [the original comparison](../../repair/results/holdout.csv).

## Geometry

N is absolute error along the concealed mesh normal. XYZ is Euclidean error. Both are in µm and give each hole equal weight. P95 averages within-hole 95th percentiles. The >100 column counts individual vertices by N. Flips counts windows with at least one nonpositive orientation test relative to the released trace, using both quad diagonals.

| Sample | Method | Holes | Mean N | Mean XYZ | P95 N | >100 µm | Rate | Flips |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| All | `villa` | 540 | 65.75 | 74.84 | 190.89 | 53,919 | 21.91% | 19 |
| All | `vc` | 540 | 65.39 | 74.33 | 188.29 | 53,753 | 21.85% | 19 |
| All | `guided` | 540 | 29.48 | 33.26 | 86.84 | 13,648 | 5.55% | 18 |
| PHerc0139 | `villa` | 180 | 67.56 | 73.85 | 200.42 | 18,171 | 22.15% | 2 |
| PHerc0139 | `vc` | 180 | 66.50 | 73.09 | 196.43 | 17,661 | 21.53% | 2 |
| PHerc0139 | `guided` | 180 | 26.09 | 28.32 | 76.01 | 2,900 | 3.54% | 2 |
| PHerc0172 | `villa` | 180 | 52.16 | 59.45 | 148.98 | 12,993 | 15.84% | 6 |
| PHerc0172 | `vc` | 180 | 51.50 | 58.28 | 145.23 | 12,986 | 15.83% | 6 |
| PHerc0172 | `guided` | 180 | 19.00 | 22.11 | 55.61 | 1,638 | 2.00% | 6 |
| PHerc1667 | `villa` | 180 | 77.54 | 91.23 | 223.27 | 22,755 | 27.74% | 11 |
| PHerc1667 | `vc` | 180 | 78.16 | 91.61 | 223.20 | 23,106 | 28.17% | 11 |
| PHerc1667 | `guided` | 180 | 43.34 | 49.36 | 128.89 | 9,110 | 11.11% | 10 |

### Paired normal errors

Δ = first minus second, in µm; positive favors the second method. Wins, ties and losses are for the second method using eight-decimal per-case scores. Intervals are descriptive: 20,000 paired resamples of four target turns within each fixed scroll. Windows from one scroll can be correlated.

| First | Second | Δ µm | 95% interval | Δ / first | Wins / ties / losses |
|:--|:--|--:|--:|--:|--:|
| `villa` | `guided` | 36.28 | [31.65, 40.55] | 55.17% | 518 / 0 / 22 |
| `villa` | `vc` | 0.37 | [-1.08, 1.65] | 0.56% | 242 / 0 / 298 |
| `vc` | `guided` | 35.91 | [31.52, 40.05] | 54.92% | 518 / 0 / 22 |

The absolute difference between the two VC per-hole mean errors had median 1.19 µm and exceeded 10 µm in 83/540 cases. The largest gap, 146.73 µm, was `PHerc1667_w035_066_strip`: 184.96 µm for `villa` and 38.23 µm for `vc`. Switching between these baselines changed the outcome against `guided` on 8 holes.

### Mean N (µm) by shape and target

| Group | Holes | `villa` | `vc` | `guided` |
|:--|--:|--:|--:|--:|
| square | 180 | 73.84 | 73.51 | 32.38 |
| strip | 180 | 52.84 | 51.39 | 25.96 |
| oblique | 180 | 70.57 | 71.26 | 30.09 |
| PHerc0139 w026 | 45 | 66.78 | 62.73 | 24.71 |
| PHerc0139 w032 | 45 | 69.67 | 66.30 | 20.80 |
| PHerc0139 w042 | 45 | 52.88 | 52.15 | 27.10 |
| PHerc0139 w055 | 45 | 80.91 | 84.84 | 31.76 |
| PHerc0172 w056 | 45 | 47.42 | 47.33 | 16.24 |
| PHerc0172 w068 | 45 | 40.72 | 40.50 | 15.35 |
| PHerc0172 w080 | 45 | 74.57 | 71.95 | 30.33 |
| PHerc0172 w092 | 45 | 45.91 | 46.21 | 14.10 |
| PHerc1667 w029 | 45 | 67.25 | 71.74 | 42.24 |
| PHerc1667 w032 | 45 | 81.94 | 82.75 | 42.01 |
| PHerc1667 w035 | 45 | 75.13 | 72.82 | 33.21 |
| PHerc1667 w038 | 45 | 85.85 | 85.33 | 55.89 |

### Where guided loses

Up to five largest increases in mean N against the direct kernel. Row and column give the top left of the measured window in the evaluation grid.

| Case | Row, column | `villa` | `guided` | Increase (µm) |
|:--|--:|--:|--:|--:|
| `PHerc1667_w038_031_strip` | 491, 330 | 23.83 | 79.06 | 55.22 |
| `PHerc0139_w042_040_square` | 202, 48 | 57.56 | 104.29 | 46.72 |
| `PHerc1667_w032_046_strip` | 360, 193 | 36.87 | 71.66 | 34.79 |
| `PHerc1667_w038_001_strip` | 377, 292 | 47.90 | 75.51 | 27.61 |
| `PHerc1667_w038_060_square` | 139, 411 | 117.31 | 140.18 | 22.86 |

### Solver status

The plain call returns only a count. A separate diagnostic replay logged Ceres summaries after the solver returned. The complete output streams had to match byte for byte before joining these diagnostics. A usable iterate can still miss convergence.

- Ceres: `CONVERGENCE` 435; `NO_CONVERGENCE` 105.
- Reported usable: 540/540. Last iteration index 2000: 105/540.
- `vc` reported convergence on 537/540 release fits.
- `guided` reported convergence on 540/540 release fits.

| Scroll | Ceres converged | No convergence | Other termination | Usable | Median last iteration |
|:--|--:|--:|--:|--:|--:|
| PHerc0139 | 146 | 34 | 0 | 180 | 627.5 |
| PHerc0172 | 155 | 25 | 0 | 180 | 643.5 |
| PHerc1667 | 134 | 46 | 0 | 180 | 937 |

Mean N (µm) grouped after fitting by Ceres termination. The groups can differ in difficulty. Both contribute to the full-sample comparison above.

| Ceres status | Holes | `villa` | `vc` | `guided` | Guided wins over `villa` |
|:--|--:|--:|--:|--:|--:|
| `CONVERGENCE` | 435 | 60.58 | 60.33 | 26.20 | 419 |
| `NO_CONVERGENCE` | 105 | 87.20 | 86.34 | 43.07 | 99 |

## Fixed CT squares

First square on every target. [CT table](ct.csv); select a case for the surface render and fixed-Z XY section. NCC is Pearson correlation over the five-depth profiles at hidden UV pixels. MAE uses raw 8-bit CT intensity levels (0–255). Means weight each usable square equally. PHerc1667 w038 had no reference signal; its geometry remains in the analysis and no square replaces it.

| Sample | Usable | NCC `villa` | NCC `vc` | NCC `guided` | MAE `villa` | MAE `vc` | MAE `guided` |
|:--|--:|--:|--:|--:|--:|--:|--:|
| All | 11/12 | 0.2571 | 0.2597 | 0.5621 | 35.2772 | 35.1713 | 24.3026 |
| PHerc0139 | 4/4 | 0.2579 | 0.2852 | 0.5505 | 35.5825 | 34.5637 | 24.6372 |
| PHerc0172 | 4/4 | 0.2646 | 0.2556 | 0.6921 | 34.3178 | 34.5812 | 19.5481 |
| PHerc1667 | 3/4 | 0.2461 | 0.2311 | 0.4042 | 36.1495 | 36.7683 | 30.1956 |
| [PHerc0139_w026_000_square](figures/PHerc0139_w026_000_square.png) | 1/1 | 0.4641 | 0.4539 | 0.7674 | 28.2046 | 28.5548 | 16.9511 |
| [PHerc0139_w032_000_square](figures/PHerc0139_w032_000_square.png) | 1/1 | 0.1220 | 0.2151 | 0.4883 | 41.5518 | 38.0147 | 27.5120 |
| [PHerc0139_w042_000_square](figures/PHerc0139_w042_000_square.png) | 1/1 | 0.2231 | 0.2382 | 0.3900 | 36.5056 | 35.9583 | 30.2998 |
| [PHerc0139_w055_000_square](figures/PHerc0139_w055_000_square.png) | 1/1 | 0.2222 | 0.2335 | 0.5565 | 36.0678 | 35.7269 | 23.7860 |
| [PHerc0172_w056_000_square](figures/PHerc0172_w056_000_square.png) | 1/1 | 0.2437 | 0.2317 | 0.5741 | 34.5961 | 34.6321 | 23.2051 |
| [PHerc0172_w068_000_square](figures/PHerc0172_w068_000_square.png) | 1/1 | 0.2023 | 0.1857 | 0.8010 | 37.9437 | 38.4845 | 16.6369 |
| [PHerc0172_w080_000_square](figures/PHerc0172_w080_000_square.png) | 1/1 | 0.3541 | 0.3487 | 0.7153 | 32.4574 | 32.6001 | 20.0042 |
| [PHerc0172_w092_000_square](figures/PHerc0172_w092_000_square.png) | 1/1 | 0.2583 | 0.2562 | 0.6780 | 32.2739 | 32.6080 | 18.3462 |
| [PHerc1667_w029_000_square](figures/PHerc1667_w029_000_square.png) | 1/1 | 0.1819 | 0.1701 | 0.3290 | 39.2742 | 39.6950 | 33.5347 |
| [PHerc1667_w032_000_square](figures/PHerc1667_w032_000_square.png) | 1/1 | 0.2501 | 0.2153 | 0.4029 | 34.7112 | 36.1111 | 29.1467 |
| [PHerc1667_w035_000_square](figures/PHerc1667_w035_000_square.png) | 1/1 | 0.3063 | 0.3080 | 0.4807 | 34.4632 | 34.4987 | 27.9054 |
| [PHerc1667_w038_000_square](figures/PHerc1667_w038_000_square.png) | 0/1 | — | — | — | — | — | — |

2,049,875 of 2,049,875 hidden UV pixels in the usable squares had at least one positive reference sample. Against the direct kernel, `guided` had higher NCC on 11/11 usable squares and lower intensity MAE on 11/11. This is a small fixed set of render comparisons.

Released mesh and CT: Vesuvius Challenge and contributors, modified and resampled, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). [Credits and source data](../../repair/DATA.md).
