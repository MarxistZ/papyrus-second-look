# Can a single local CT block flag an implausible proposal?

Local exploratory plan · 30 December 2026. The original candidate counts,
labels, out-of-fold scores, other CT studies, and a post hoc inspection of
the largest discrepancy on PHerc0139 w055 are known. The w055 estimate
crosses a dark area in one view. No alert score or outcome by this new cue
has been computed. The frozen fit, eligibility checks, severity label and
existing priority model will remain unchanged. This is a retrospective
diagnostic, with no external timestamp or new ground truth.

**Sample.** Start with all 232 large enclosed geometry-only copies in
`evidence/exports.csv`. Treat the 66 PHerc0139 copies as development.
Tabulate the other two scrolls separately and also report their summed
counts. Retain all 232 in a separate combined result. Keep the same
within-scroll inspection budget as in `triage/PLAN.md`: the leading
quarter, rounded up in each scroll (17, 32 and 11 slots). A positive
case has any >100 µm discrepancy along the hidden normal. This is a proxy
for risk, and previous inspection of other results can bias the design.

**One block per copy.** Recompute each proposal on the same masked inputs
and check its output digest. Use registered uint8 128³ CT blocks at L0 on
PHerc0139 and PHerc0172 and L2 on PHerc1667. Divide predicted coordinates
by the level factor; round to the nearest voxel with ties to the higher
integer. Use only newly predicted chart sites. Select the block containing
the most sites whose 3×3×3 neighbourhood lies entirely in that block,
breaking ties by ascending Z,Y,X block key. Freeze the schedule before
acquisition. Reuse matching, verified local blocks and fetch any remaining
objects from the official public bucket. Budget: at most 232 × 2 MiB.
Never substitute a failed download. Confirm any sparse zero fills against
the pinned level metadata and an exact S3 listing as in the other studies.

**Cue.** For each eligible site take the median of the 27 stored voxels.
Convert it to the fraction of all nonzero voxels in that block with lower
intensity, plus half the fraction of equal intensity. A zero median has
rank zero. Use the lower quartile of site ranks, with NumPy's linear
interpolation. Smaller values receive earlier inspection. A block with no
nonzero voxels or fewer than four eligible sites is unmeasurable and goes
first; report its count. No sampling of the hidden reference. No tuning.

**Comparisons.** Use the recorded out-of-fold score, the iteration count
cue, the one-block cue alone and a fixed average of the within-scroll
ordinal ranks of the one-block cue and out-of-fold score. Give tied
values their average rank. Break final ties by case identifier. Report
captures in the prescribed slots and list new catches and losses against
the out-of-fold order. Compare only on identical copies. Publish any
unfavourable result with the method if this comparison is released.

This study cannot validate automatic acceptance, time saved or physical
accuracy. A local CT block can cover a small fraction of an opening.
Illumination, local material density, missing signal, registration and
specimen-specific conventions may dominate. No extra CT enters the fit.
