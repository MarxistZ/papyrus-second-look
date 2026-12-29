"""Make one new TIFXYZ review copy from a bounded, explicitly selected opening."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from crossings import GuideFaces, count_crossings
from mesh import read, valid, write
from review import review
from solver import Guide, estimate


def fingerprint(x):
    return hashlib.sha256(memoryview(np.ascontiguousarray(x))).hexdigest()


def parse_region(xyz, box, panel):
    y, x, h, w = box
    if not (0 <= y <= xyz.shape[0]-h and 0 <= x <= xyz.shape[1]-w and
            9 <= h <= 48 and 9 <= w <= 48):
        raise ValueError("ROI must lie in the chart and have 9–48 rows and columns")
    region = np.s_[y:y+h, x:x+w]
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


def run(target, guide_a, guide_b, box, shape_zyx, output=None, panel=False):
    paths = [Path(p).resolve() for p in (target, guide_a, guide_b)]
    if len(set(paths)) != 3:
        raise ValueError("Three different charts are required")
    if len(shape_zyx) != 3 or min(shape_zyx) < 1:
        raise ValueError("Supply positive Z Y X dimensions")
    if output is not None:
        dest = Path(output).resolve()
        if dest.exists() or any(p in dest.parents for p in paths):
            raise ValueError("Output must be new and outside the inputs")
    x, meta = read(paths[0])
    if x[..., 0].size > 4_000_000:
        raise ValueError("Crop large charts to four million samples per input first")
    region, local, m = parse_region(x, box, panel)
    scale = meta["scale"]
    if not np.isclose(*scale, rtol=1e-5):
        raise ValueError("Expected isotropic site spacing")
    step = 1. / scale[0]
    guides = []
    hashes = [fingerprint(x)]
    for path in paths[1:]:
        g, data = read(path)
        if g[..., 0].size > 4_000_000:
            raise ValueError("Crop large charts to four million samples per input first")
        if not np.allclose(data["scale"], scale, rtol=1e-5):
            raise ValueError("Use equal scale in a common voxel frame")
        hashes.append(fingerprint(g))
        guides.append(Guide(g, step))
    if len(set(hashes)) != 3:
        raise ValueError("Duplicate input grids")
    pred, run_info = estimate(local, m, step, guides)
    proposed = pred["guided"]
    checks = review(local, proposed, m, step, guides, run_info)
    if np.any(proposed < 0) or np.any(proposed > np.array(shape_zyx[::-1]) - 1):
        raise ValueError("The selected region exceeds the scan bounds")
    if not checks["hold"]:
        # Independently check the float32 candidate as it will be serialized.
        # Release the point indices first to bound memory on dense charts.
        del guides, g
        faces = [GuideFaces(read(p)[0], step) for p in paths[1:]]
        checks.update(count_crossings(proposed, m, faces))
        if checks["cross_any"]:
            checks["hold"] = "triangle intersects a guide"
    record = {"status": "HOLD" if checks["hold"] else "REVIEW", "input_xyz_sha256": hashes,
              "box_rc_hw": list(map(int, box)), "sites": int(m.sum()),
              "shape_zyx": list(map(int, shape_zyx)), "panel": bool(panel),
              **run_info, **checks}
    if output is not None and not checks["hold"]:
        # Preserve every other point including holes outside this selection.
        result = x.copy()
        result[region][m] = proposed[m]
        changed = np.any(result.view(np.uint32) != x.view(np.uint32), axis=-1)
        if changed.sum() != m.sum() or not np.array_equal(changed[region], m):
            raise ValueError("Unexpected change set")
        record["changed_rc_in_box"] = np.column_stack(np.nonzero(m)).tolist()
        write(output, result, scale, provenance=record)
        del record["changed_rc_in_box"]
        record["written"] = True
    else:
        record["written"] = False
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    parser.add_argument("guide_a", type=Path)
    parser.add_argument("guide_b", type=Path)
    parser.add_argument("--box", type=int, nargs=4, metavar=("ROW", "COL", "H", "W"), required=True)
    parser.add_argument("--shape-zyx", type=int, nargs=3, required=True)
    parser.add_argument("--out", type=Path, help="New directory; omitted means dry run")
    parser.add_argument("--panel", action="store_true", help="Experimental one-sided extension of a standalone crop")
    args = parser.parse_args()
    try:
        record = run(args.target, args.guide_a, args.guide_b, args.box, args.shape_zyx, args.out, args.panel)
    except (ValueError, OSError, ArithmeticError, RuntimeError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(record, indent=2, allow_nan=False))
    return 2 if record["status"] == "HOLD" else 0


if __name__ == "__main__":
    raise SystemExit(main())
