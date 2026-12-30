"""Make one new TIFXYZ review copy from a bounded, explicitly selected opening."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from crossings import GuideFaces, count_crossings, internal_crossings
from mesh import read as read_chart, valid, write
from review import review
from selection import TiledGuide, add_selection, conflict_box, edge_panel, hide_interior, rectangle, selected_box
from solver import Guide, estimate


def fingerprint(x):
    return hashlib.sha256(memoryview(np.ascontiguousarray(x))).hexdigest()


def read(path):
    """Turn malformed metadata and missing TIFF pages into CLI input errors."""
    try:
        xyz, meta = read_chart(path)
    except (KeyError, TypeError, IndexError, OverflowError) as exc:
        raise ValueError("Expected TIFXYZ metadata and three complete coordinate planes") from exc
    if any(type(v) not in (int, float) for v in meta["scale"]):
        raise ValueError("Scale must contain two JSON numbers")
    return xyz, meta


def parse_region(xyz, box, panel):
    region = rectangle(xyz, box)
    y, x, h, w = box
    local = xyz[region]
    m = ~valid(local)
    if ndi.label(m, structure=np.ones((3, 3)))[1] != 1 or m.sum() > 1800:
        raise ValueError("Select exactly one connected opening with at most 1800 sites")
    if panel:
        if h > 16 or m[:4].any() or not m[4:].all():
            raise ValueError("Panel requires four intact top rows, then 5–12 entirely absent rows")
        if y + h != xyz.shape[0] or x != 0 or w != xyz.shape[1]:
            raise ValueError("Use a cropped, standalone chart for an open-edge panel")
    elif m[:4].any() or m[-4:].any() or m[:, :4].any() or m[:, -4:].any():
        raise ValueError("An intact four-site collar must surround the opening")
    return region, local, m


def surface_checks(checks, proposed, mask, faces, target):
    """Keep guide and same-chart failures separate in the review record."""
    checks.update(count_crossings(proposed, mask, faces))
    checks["target_intersections"] = count_crossings(proposed, mask, [target])
    reasons = [checks["hold"]]
    if checks["cross_any"]:
        reasons.append("triangle intersects a guide")
    if checks["target_intersections"]["cross_any"]:
        reasons.append("triangle intersects the measured target")
    if not any(reasons):
        checks["patch_cross_any"] = internal_crossings(proposed, mask, target.step)
        if checks["patch_cross_any"]:
            reasons.append("intersection within the proposed patch")
    checks["hold"] = "; ".join(x for x in reasons if x)


def run(target, guide_a, guide_b, box, shape_zyx, output=None, panel=False, *,
        adjust=None, refit=False, edge=None, conflict=None):
    paths = [Path(p).resolve() for p in (target, guide_a, guide_b)]
    if len(set(paths)) != 3:
        raise ValueError("Three different charts are required")
    if len(shape_zyx) != 3 or any(type(v) is not int or not 1 <= v < 2**31 for v in shape_zyx):
        raise ValueError("Supply positive Z Y X dimensions")
    if output is not None:
        if Path(output).is_symlink():
            raise ValueError("Output must be a new directory, not a symlink")
        dest = Path(output).resolve()
        if dest.exists() or any(p in dest.parents for p in paths):
            raise ValueError("Output must be new and outside the inputs")
    if conflict is not None:
        if box is not None or refit or panel or edge is not None:
            raise ValueError("A ranked conflict requires a full target without other selections")
        refit = True
    if sum((bool(panel), bool(refit), edge is not None)) > 1:
        raise ValueError("Select only one of panel, edge or refit")
    whole, meta = read(paths[0])
    if whole[..., 0].size > 4_000_000:
        raise ValueError("Use a target of at most four million sites")
    original_hash = fingerprint(whole)
    selection = {"target_xyz_sha256": original_hash, "refit": bool(refit)}
    x = whole
    if edge is not None:
        x = edge_panel(whole, box, edge)
        selection.update(edge=edge, source_box_rc_hw=list(map(int, box)))
        box = (0, 0, *x.shape[:2])
        panel = True
    scale = meta["scale"]
    if not np.isclose(*scale, rtol=1e-5, atol=0):
        raise ValueError("Expected isotropic site spacing")
    step = 1. / scale[0]
    guides = []
    hashes = [fingerprint(x)]
    for path in paths[1:]:
        g, data = read(path)
        if not np.allclose(data["scale"], scale, rtol=1e-5, atol=0):
            raise ValueError("Use equal scale in a common voxel frame")
        hashes.append(fingerprint(g))
        build = TiledGuide if g[..., 0].size > 4_000_000 else Guide
        guides.append(build(g, step))
    if len(set(hashes)) != 3 or original_hash in hashes[1:]:
        raise ValueError("Duplicate input grids")
    if conflict is not None:
        box, selection["conflict"] = conflict_box(whole, step, guides, conflict)
    measured = hide_interior(whole, box) if refit else whole
    region, local, m = parse_region(measured if refit else x, box, panel)
    limit = np.asarray(shape_zyx[::-1])-1
    if np.any(x[region] > limit):
        raise ValueError("Selected input lies outside the scan")
    pred, run_info = estimate(local, m, step, guides)
    proposed = pred["guided"]
    checks = review(local, proposed, m, step, guides, run_info)
    ct_record = {"ct": {"status": "not run: geometry held"}} if adjust is not None else {}
    if np.any(proposed < 0) or np.any(proposed > limit):
        raise ValueError("The selected region exceeds the scan bounds")
    del g
    if adjust is None or checks["hold"]:
        del guides

    def index(grid_to_test, margin=0.):
        bounds = (grid_to_test.min((0, 1)).astype(float) - margin,
                  grid_to_test.max((0, 1)).astype(float) + margin)
        faces = []
        for p, expected in zip(paths[1:], hashes[1:]):
            grid, attrs = read(p)
            if fingerprint(grid) != expected or not np.allclose(attrs["scale"], scale, rtol=1e-5, atol=0):
                raise ValueError("Guide changed during fitting")
            faces.append(GuideFaces(grid, step, bounds=bounds))
            del grid
        return faces, bounds

    if not checks["hold"] or refit:
        # The bounded CT step is <= 2.51 voxels at a factor of at most
        # four. Every query is checked against these bounds in GuideFaces.
        faces, bounds = index(proposed, 11. if adjust is not None else 0.)
        # Check *all* unchanged complete target cells, including those far
        # from the opening in chart coordinates. Exclude the concealed patch.
        target_faces = GuideFaces(measured, step, bounds=bounds)
        surface_checks(checks, proposed, m, faces, target_faces)
        if adjust is not None and not checks["hold"]:
            original_checks = checks.copy()
            refined, log = adjust(proposed.copy(), m.copy())
            if (refined.shape != proposed.shape or refined.dtype != np.float32
                    or not np.isfinite(refined).all() or np.any(refined < 0)
                    or np.any(refined > limit)
                    or not np.array_equal(refined[~m].view("u4"), proposed[~m].view("u4"))):
                raise ValueError("Invalid refinement or altered anchor")
            checks = review(local, refined, m, step, guides, run_info)
            surface_checks(checks, refined, m, faces, target_faces)
            if not checks["hold"] and (log.get("status") != "proposed"
                                       or np.array_equal(refined[m], proposed[m])):
                checks["hold"] = "insufficient CT signal or no measurable update"
            ct_record = {"ct": log, "before_ct": original_checks}
            proposed = refined
    if refit:
        # Compare the input only after completing the blind fit and vetoes.
        previous = x[region]
        old_faces, _ = index(previous)
        selection["previous_guide_intersections"] = count_crossings(previous, m, old_faces)
        movement = np.linalg.norm(proposed[m].astype(float) - previous[m], axis=1)
        selection["change_xyz_voxels"] = {"mean": float(movement.mean()), "max": float(movement.max())}
    record = {"status": "HOLD" if checks["hold"] else "REVIEW", "input_xyz_sha256": hashes,
              "box_rc_hw": list(map(int, box)), "sites": int(m.sum()),
              "shape_zyx": list(map(int, shape_zyx)), "panel": bool(panel),
              **selection, **run_info, **checks, **ct_record}
    if output is not None and not checks["hold"]:
        # Preserve every other point including holes outside this selection.
        result = x.copy()
        result[region][m] = proposed[m]
        changed = np.any(result.view(np.uint32) != x.view(np.uint32), axis=-1)
        allowed = np.zeros_like(changed)
        allowed[region] = m
        if (changed & ~allowed).any() or (not refit and not np.array_equal(changed, allowed)):
            raise ValueError("Unexpected change set")
        record["changed_sites"] = int(changed.sum())
        record["changed_rc_in_box"] = np.column_stack(np.nonzero(m)).tolist()
        if refit:
            # A review copy can reconstruct the original chart for readback.
            # The estimator saw -1 at these sites, including during vetoes.
            record["previous_xyz"] = x[region][m].tolist()
        record["output_xyz_sha256"] = fingerprint(result)
        write(output, result, scale, provenance=record)
        del record["changed_rc_in_box"]
        record.pop("previous_xyz", None)
        record["written"] = True
    else:
        record["written"] = False
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    parser.add_argument("guide_a", type=Path)
    parser.add_argument("guide_b", type=Path)
    add_selection(parser)
    parser.add_argument("--shape-zyx", type=int, nargs=3, required=True)
    parser.add_argument("--out", type=Path, help="New directory; omitted means dry run")
    args = parser.parse_args()
    try:
        record = run(args.target, args.guide_a, args.guide_b, selected_box(args), args.shape_zyx,
                     args.out, args.panel, refit=args.refit is not None, edge=args.edge,
                     conflict=args.conflict)
    except (ValueError, OSError, ArithmeticError, RuntimeError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(record, indent=2, allow_nan=False))
    return 2 if record["status"] == "HOLD" else 0


if __name__ == "__main__":
    raise SystemExit(main())
