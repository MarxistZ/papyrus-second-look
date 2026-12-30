"""Offline, post-hoc formula comparisons on measured TIFXYZ grids.

SPDX-License-Identifier: MIT
Copyright (c) 2026 Papyrus Second Look contributors.
Derived measurements: Vesuvius Challenge, CC BY-NC 4.0. See README.md.

Uses Second Look's existing scorer. No other project's software is needed.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.interpolate import RBFInterpolator
from scipy.sparse.linalg import spsolve


def fixed_mask_spline(source, hole):
    """Independent thin-plate RBF for a supplied mask and two-site border."""
    border = ndi.maximum_filter(hole, size=5, mode="constant") & ~hole
    if border.sum() > 512:
        raise ValueError("The fixed tests must not trigger border subsampling")
    obs, query = np.argwhere(border), np.argwhere(hole)
    center = obs.mean(axis=0)
    extent = max(1.0, abs(obs - center).max())
    model = RBFInterpolator((obs - center) / extent, source[border].astype(float),
                            kernel="thin_plate_spline", degree=1, smoothing=1e-4)
    out = source.copy()
    out[hole] = model((query - center) / extent)
    return out, int(border.sum())


def curvature_start(source, hole):
    """Geometry term only, in level-zero voxels (Scrollphase METHOD, step 1)."""
    from solver import system
    lap = system(hole).lap
    square = lap @ lap
    free = hole.ravel()
    known = source[~hole].astype(float)
    origin = known[0]

    def extend(matrix):
        rows = matrix.tocsr()[free]
        rhs = -(rows[:, ~free] @ (known - origin))
        x = spsolve(rows[:, free].tocsc(), rhs)
        if abs(rows[:, free] @ x - rhs).max() > 1e-6:
            raise ArithmeticError("Large residual in clamped system")
        return x + origin

    plate = extend(square)
    delta = extend(square @ (lap + 0.20 * sparse.eye(lap.shape[0]))) - plate
    out = source.copy()
    out[hole] = plate + delta / np.sqrt(1 + np.sum(delta**2, axis=1, keepdims=True) / 64)
    check = source.copy()
    check[hole] = plate
    return out, check


def straight_off(source, hole):
    """Initial extension when CT following is disabled and no clicks are given."""
    if hole[:4].any() or not hole[4:].all():
        raise ValueError("Expected exactly four visible anchor rows")
    step = (source[3] - source[0]) / np.float32(3)
    direction = np.stack([step[max(0, i-2):i+3].mean(axis=0) for i in range(len(step))])
    out = source.copy()
    out[4:] = source[3] + np.arange(1, len(source)-3, dtype=np.float32)[:, None, None] * direction
    return out


def first_front(source, cache, scroll, requested):
    """Chunk requirement at the initial edge only, before any midpoint reads."""
    from ct import LEVEL
    if LEVEL[scroll] != 0:
        return {"projection_input": "wrong_level"}
    # Round positive L0 coordinates to the nearest 3-voxel lattice point.
    xyz = np.floor(source[3] / np.float32(3) + np.float32(0.5)).astype(int) * 3
    needed = set()
    for zyx in xyz[:, ::-1]:
        starts, ends = (zyx - 54) // 128, (zyx + 54) // 128
        needed.update(itertools.product(*(range(a, b+1) for a, b in zip(starts, ends))))
    keys = [Path("ct") / scroll / "0" / str(z) / str(y) / str(x) for z, y, x in needed]
    requested.update(keys)
    files = [cache / path for path in keys]
    absent = sum(not p.is_file() or p.stat().st_size != 128**3 for p in files)
    return {"projection_input": "partial" if absent else "initial_front_only",
            "initial_chunks": len(files), "initial_absent": absent}


def measurements(path, method):
    with path.open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["method"] == method]
    grouped = {r["case"]: r for r in rows}
    if len(grouped) != len(rows):
        raise ValueError(f"Duplicate {method} row")
    return grouped


def cases(args, fresh):
    from benchmark import SCANS
    from download import NAMES, digest, folder
    from mesh import read, valid
    from sampling import Case, shape
    root = args.scanfit if fresh else args.repair
    manifest = json.loads((root / ("mesh-sha256.json" if fresh else "sha256.json")).read_text())
    spec = json.loads((root / "triplets.json").read_text()) if fresh else SCANS
    cache = args.fresh_cache if fresh else args.cache
    source = root / "fresh.csv" if fresh else root / "results" / "holdout.csv"
    original = measurements(source, "guided")
    if len(original) != (42 if fresh else 900):
        raise ValueError("Unexpected benchmark size")
    seen = set()
    for sc, desc in spec.items():
        step = SCANS[sc]["stride"]
        for turn in desc["targets" if fresh else "test"]:
            chart = folder(cache, sc, turn)
            for file in NAMES:
                if digest(chart / file) != manifest[desc["meshes"][str(turn)] + file]:
                    raise ValueError("Mesh checksum mismatch")
            xyz, meta = read(chart)
            target = xyz[::step, ::step]
            for name, r in original.items():
                if r["scroll"] != sc or int(r["turn"]) != turn:
                    continue
                kind, row, col = r["kind"], int(r["row"]), int(r["col"])
                if kind == "interior":
                    mask = np.pad(np.ones((13, 13), bool), 4)
                elif kind in ("top", "bottom"):
                    mask = np.ones((12, 21), bool)
                    mask[:4] = False
                else:
                    mask = shape(kind)
                block = target[row:row+mask.shape[0], col:col+mask.shape[1]]
                if kind == "top":
                    block = block[::-1]
                if (int(r["stride"]) != step or int(r["n"]) != mask.sum()
                        or block.shape[:2] != mask.shape or not valid(block).all()):
                    raise ValueError(f"Input differs from manifest: {name}")
                c = Case(sc, turn, int(name.split("_")[2]), kind, row, col, step,
                         step / meta["scale"][0], block.copy(), mask)
                if name != c.name:
                    raise ValueError("Case identity mismatch")
                seen.add(name)
                yield c
    if seen != original.keys():
        raise ValueError("Not all benchmark cases were read")


def evaluate(args):
    from benchmark import scores
    reference = measurements(args.repair / "results" / "holdout.csv", "plate")
    rows = []
    requested = set()
    for fresh in (False, True):
        for c in cases(args, fresh):
            source, hole = c.source, c.missing
            if np.any(source[hole] != -1):
                raise ValueError("Hole not masked")
            if c.kind in ("top", "bottom", "panel"):
                row = scores(c, "straight_off", straight_off(source, hole))
                if fresh:
                    row.update(first_front(source, args.fresh_cache, c.scroll, requested))
                rows.append(row)
            else:
                spline, size = fixed_mask_spline(source, hole)
                curved, plate = curvature_start(source, hole)
                if not fresh:
                    check = scores(c, "plate", plate)
                    if abs(float(reference[c.name]["mean_normal_um"]) - check["mean_normal_um"]) > 0.001:
                        raise ValueError(f"Plate check failed: {c.name}")
                rows.extend([dict(scores(c, "mask_tps", spline), anchors=size),
                             scores(c, "curvature_start", curved)])
    if len(rows) != 2 * (720 + 14) + 180 + 28:
        raise ValueError("Incomplete measurements")
    missing = requested.copy()
    print("Distinct first-front CT requests at L0:", len(requested))
    for label, cache in (("fresh", args.fresh_cache), ("combined", args.cache)):
        missing = {p for p in missing if not (cache / p).is_file() or (cache / p).stat().st_size != 128**3}
        print(label, "missing chunks:", len(missing), "raw bytes:", len(missing) * 128**3)
    return rows


def summarize(rows):
    for kinds in (("square", "strip", "oblique"), ("small",), ("panel",),
                  ("interior",), ("top", "bottom")):
        for method in ("mask_tps", "curvature_start", "straight_off"):
            group = [r for r in rows if r["kind"] in kinds and r["method"] == method]
            if not group:
                continue
            print(kinds, method, "n", len(group),
                  "normal", round(np.mean([r["mean_normal_um"] for r in group]), 4),
                  "xyz", round(np.mean([r["mean_xyz_um"] for r in group]), 4),
                  ">100", sum(r["over100"] for r in group),
                  "flips", sum(r["flips_ref"] > 0 for r in group))
    print("Initial CT front:", {k: sum(r.get("projection_input") == k for r in rows)
                                for k in ("partial", "initial_front_only", "wrong_level")})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repair", "scanfit", "cache", "fresh-cache", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    args = p.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    sys.path.insert(0, str(args.repair.resolve()))
    rows = evaluate(args)
    summarize(rows)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with args.out.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: f"{v:.8f}" if isinstance(v, (float, np.floating)) else v
                             for k, v in r.items()})


if __name__ == "__main__":
    main()
