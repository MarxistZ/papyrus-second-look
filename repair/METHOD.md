# Method and comparators

## A local estimate from two adjacent turns

Imagine a hole in a winding that is much closer to the inner guide on one side than on the other. The midpoint of the guides bends with the missing chart, but at the rim it is already displaced from the measured surface. We estimate this displacement on the visible rim, extend the displacement as a smooth field, and subtract it from the midpoint inside the gap. We then solve for the 3D mesh while preserving how the measured grid stretches and shears. No CT or surface predictions enter that solve.

**Inputs.** One selected opening in a single TIFXYZ chart and two complete or partial guide charts, one turn either side, registered to the same voxel frame. UV origins and array sizes may differ. Coordinates below are divided by the nominal mesh step. The CLI requires equal isotropic scales and a known scan extent. `solver.py` and `review.py` implement the fitting and the original screen. `crossings.py` adds a final export veto.

1. **Anchor a plate.** Minimize squared second differences along rows and columns plus twice the squared mixed first differences. Denote the stacked weighted differences by H. Solve for all missing coordinates jointly, clamping every measured point. The design uses an intact four-vertex collar. For the separate one-sided experiment, use the four preceding rows and free boundary conditions elsewhere.
2. **Locate the guides.** At each plate site P, let n be the normalized cross product of grid derivatives. On each guide choose the nearest sample G having a valid four-neighbor stencil, with its own normal g. The signed height is `(G-P)·g × sign(n·g) / max(|n·g|,0.7)`. Thus reversing a guide's indexing does not reverse the height. Assign the lower and upper guide using median height order on a three-site rim, once per opening. Never sort individual rays to hide a crossing. This is a local tangent approximation; it can fail at folds or on a nearby nonlocal part of a chart.
3. **Measure asymmetry.** For lower and upper heights a,b set `z=(a+b)/2` and width `b-a`. Let s be the median of usable signed rim distances `-a,b` clipped to [1,4]. Confidence q falls at grazing normals, large tangential residuals, reversed or distant guides, and unlikely widths. Its exact linear ramps are in `Guide.project` and `evidence`. Solve the four-neighbor discrete Dirichlet problem inside the opening with boundary data `q × clip(z,-s,s)`. Call that harmonic extension B. Our normal target is **t = z − B**. The matched midpoint ablation sets B to zero.
4. **Continue the metric.** In each of four grid directions (rows, columns, both diagonals), measure edge lengths whose endpoints are known, clip measurements at ±10% of the directional median and extend them to the remaining edges harmonically. These length fields L carry local anisotropy and shear across a gap.
5. **Solve.** Set `w = 0.20 q / (s⁴ max(1,(b-a)/(1.6s))²)`. First solve `min ||H d||² + Σ w(d-t)²` with zero displacement on the frame. Initialize `X0=P+d n`. Then jointly adjust XYZ of the missing vertices, holding all others fixed, by L-BFGS with analytic gradient and this objective:

   ```
   0.8 ||H X||²
   + 45 Σ_edges k_ij (||X_i - X_j|| - L_ij)²
   + Σ_missing w_i ((X_i - P_i)·n_i - t_i)²
   + 0.01 Σ_missing ||X_i - X0_i||².
   ```

   `k=1` on axial edges and `0.5` on diagonals. These weights are empirical. Weak guide support relaxes the fit toward the same metric-only prior used by the `elastic` control. A bounded nonconvex solve can find a local minimum.

## What the export checks can establish

Inspect float32 outputs before writing. Require convergence, unchanged anchors, positive finite coordinates inside the specified local scan bounds, edge-length ratios from 0.65 to 1.40, and orientation cosine at least 0.35 relative to the initial plate on both triangulations. At least 80% of the rim and fill must have usable opposing tangent planes with positive clearance; at most 1% of the filled sites can lie clearly outside supported bounds. This screen was fixed before scoring the holdout.

After inspecting development CT, we added a separate **export veto**. Test every affected target quad against both guide charts. Centroid-radius queries and bounding boxes are only a broad phase. For every remaining pair, test all four combinations of quad diagonals, in both directions, for an edge piercing the open interior of a triangle. A single such hit holds the proposal. The published study counts refer to this guide test.

The current exporter additionally checks every new quad against the **unchanged, measured target**, including cells far from the opening in UV. [A real edge on w035](../scanfit/NATURAL.md) motivated this extra veto. The check uses the chart after masking any requested refit. [One more large-gap proposal was held](../evidence/README.md#replaying-the-current-exporter) when replaying the original offers.

For a patch that has cleared the preceding checks, the exporter also tests **distinct pairs of affected quads** inside the patch. Each pair with overlapping bounds is tested under the same four diagonal combinations. A quad is never tested against a different triangulation of itself. `patch_cross_any` counts the number of distinct affected cells involved in a strict crossing. Missing means the test was not reached. If CT is requested, the adjusted patch must clear the same checks again. These checks never change the estimated coordinates. They exclude coplanarity and edge or vertex contact, apply only to the triangulated grids, and cannot identify the intended winding.

No test certifies a physically intact sheet. Inspect the input, both neighboring windings and several raw XY slices before accepting a proposal. Never trust the inferred positions as annotations without verifying them. The software cannot infer an intentional cut, a true tear, or a layer hidden by wrongly supplied guides.

## Comparison scope

All methods see the same visible samples. The guide-aware controls and estimator variants use exactly the same two guide arrays, with identical geometry and local coordinate frames.

| Name in results | Definition |
|---|---|
| `hermite` | Cubic Hermite on measured row and column chords using one-sided unit-grid derivatives, blended by inverse squared effective distance to the ends. |
| `plate` | The clamped discrete thin plate from step 1. |
| `vc` | Independent minimization of the VC3D inpainting loss: a 4-neighbor harmonic initialization followed by squared relative spacing-ratio and squared `1−cos(angle)` residuals on grid lines. Two-ring ROI and upper median measured edge length. L-BFGS-B up to 5,000 iterations; **not a native Ceres run**. No VC or Hermite score on open panels. |
| `villa` | [Separate, direct C++ comparison](../native/README.md) on the same 540 large enclosed openings. One-argument `inpaintSurfaceHoles` call with automatic spacing and 2,000 Ceres iterations maximum. Only masked target coordinates enter the kernel. |
| `elastic` | Same two-stage solver, continued lengths, diagonals, stiffness, regularization and stopping rule; zero guide weight. |
| `midpoint` | Move to the uncorrected midpoint on rays with confidence >0.25. Keep the plate elsewhere. |
| `offset` | Apply the rim-corrected normal offset directly, scaled by q, omitting the elasticity solve. |
| `mid_elastic` | Full same-input solver without rim-bias subtraction, including the same q, length fields and optimizer. |
| `guided` | Full model. |

Two extra controls were added after the first 900-case evaluation. `half` simply averages the `elastic` and `mid_elastic` positions. `blend` fits a single constant mixing weight on the 72 large development cases and applies it unchanged to all 540 large test cases. The weighted median solution is implemented in `blend_check.py`. The CT plates also include the stronger of these two additional geometry controls, `half`. Neither supplemental comparison changes the original methods.

The method targets the case of a missing region **between already traced turns**. Its use of adjacent turns is related to [VC3D Copy Out/In and Lasagna](https://scrollprize.org/2026_open_problems). Closest-point guides and interpolation are established ideas. The tested contribution is the registered, rim-corrected inter-wrap field together with the four length fields, measurable against the same solver without the correction. Current work also includes [Papyrus Gaps](https://github.com/yevmarusenko/papyrus-gaps) for small holes, [CT Mend](https://github.com/eddieran/vesuvius-ct-mend) for CT-assisted proposals and [Scrollphase Repair](https://github.com/ScrollPrize/villa/pull/3135) using M7 profiles. No direct score comparison is claimed with these packages, the neural tracer, GrowPatch, or full-volume fitting.

The `vc` comparator follows the mathematical residuals in [InpaintSurface.cpp at 4d992c0](https://github.com/ScrollPrize/villa/blob/4d992c060f542cb752879f5185bbf6e938a22e83/volume-cartographer/core/src/InpaintSurface.cpp); the [TIFXYZ description](https://github.com/ScrollPrize/villa/blob/4d992c060f542cb752879f5185bbf6e938a22e83/lasagna/tifxyz_format.md) documents the storage convention. Only the separate `villa` study compiles that inpainting kernel. The two versions had similar means, but differed by over 10 µm in 83 holes. The original figures and tables retain `vc` throughout.
