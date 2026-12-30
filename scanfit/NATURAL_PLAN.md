# Natural openings: local search plan

30 December 2026 UTC. Exploratory, offline, recorded before this search; no
external registration or trusted timestamp. The original studies, including
the earlier survey of enclosed holes and the CT example of one absent point on
PHerc0172 w068, were already known. This is a feasibility check, not a new
test of reconstruction accuracy.

1. Use the union of the two frozen input lists (`repair/scans.json` and
   `scanfit/triplets.json`), with their original SHA-256 manifests. A target
   must have **both** immediately neighbouring turns available on the same
   registered scan. This includes former guide turns. Report targets excluded
   for lack of guides. Ignore other files. Do not fetch any data.
2. Primary search: slide an axis-aligned **12 x 21** panel over each target
   in all four outward directions. Read four complete rows (84 measured
   positions) and eight completely absent rows (168 published `-1` triplets)
   from the chart itself. Require the absent region to be connected through
   absent sites to the exterior (8-connectivity). Do not erase vertices,
   extend the array with padding or rotate by interpolation. Record native
   coordinates and all overlapping placements; these are not independent
   observations. Use the original step (stride 1 except stride 3, phase zero,
   for PHerc1667); for a coarse panel require **every** native site in the
   measured rectangle through the last anchor row to be valid, and **every**
   native site beyond it in the entire footprint to be absent. Separately
   search PHerc1667 at stride 1, keeping this different scale identifiable.
3. Secondary search: count every 8-connected enclosed component on the
   native targets. Use its tight box plus four sites per side. Keep only a
   single opening with an intact rim, size limits and other input checks of
   `repair.parse_region`. No edits to create a suitable opening. An order
   conflict at existing coordinates is not a hole.
4. List the candidate counts before fitting. For each contiguous run of
   starts along an edge, fit the first and last starts and every 21st start
   from the first. Also fit **every** start for which the cached CT could cover
   the four measured rows (all trilinear neighbours at the 84 positions).
   This is a necessary condition for the prescribed full-panel CT request,
   including its six-voxel margin. Fit all qualifying enclosed components.
   Retain counts of untested overlaps. Select using only availability and
   chart validity, never reference errors, visual quality or CT brightness.
5. Run the unchanged `guided` solver. Assess the original review rules,
   native scan bounds and strict guide triangle crossings. Compute the full
   CT request from that geometry only (`fresh_test.requirements`). Use the
   union of the two verified CT caches, including only the original documented
   sparse fills. A partial crop must not be used for fitting. Apply
   `fresh_test.locked` to every fully covered, in-bounds fit, including held
   fits where calculable. Check the result again with the same rules. Keep
   **every** previous hold; a failed check or missing check cannot grant
   review. Verify unchanged measured coordinates bit for bit. Never produce
   a merged chart or a training label.
6. Report all outcomes by scroll, task and scale, including failures,
   original holds, absent coverage, unusable signal and new holds. For a
   fully supported example, show registered CT with the two curves and the
   measured boundary, using a common contrast. Prefer an eligible panel over
   an enclosed component and the original step over an alternative step;
   break ties by ascending turn, native row and column, then direction.
   For a scroll without a supported panel, provide the exact missing CT keys
   and incremental byte budget of the least costly in-bounds panel passing
   the original checks (then the same tie rule). If none passes, distinguish
   a held example from a viable request. No access to unknown coordinates,
   no claims of recovered area, correct sheet identity, reading or adoption.

The chart grid can end at a segmentation crop, physical break or arbitrary
stopping point. A missing entry establishes only that this particular grid
has no coordinate there. Even a passing extension can retrace a surface
elsewhere or follow the wrong winding.
