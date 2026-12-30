"""Sensitivity to incomplete CT coverage in the midpoint ablation.

SPDX-License-Identifier: MIT
Copyright (c) 2026 Papyrus Second Look contributors.
Derived measurements: Vesuvius Challenge, CC BY-NC 4.0. See README.md.

Remove a ray on both sides of the comparison if either proposal lacks any
trilinear corner at any requested depth. No substitute intensities are used.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from ct_controls import rays, verify_meshes
from geometry_controls import cases, measurements


def coverage(paths, absent):
    from ct import CHUNK
    lo_corner = np.floor(np.stack(paths)[..., ::-1]).astype(int)
    lo, hi = lo_corner // CHUNK, (lo_corner + 1) // CHUNK
    usable = np.ones(paths[0].shape[:2], dtype=bool)
    for block in absent:
        unusable = np.all((lo <= block) & (hi >= block), axis=-1)
        usable &= ~unusable.any(axis=0)
    return usable


def restricted(base, hole, crop, support, factor):
    """Integrate only sampled edges, using the locked flow settings."""
    from profile_flow import evidence, sampling_matrix
    from solver import system
    xyz, n = rays(base, factor)
    depths = np.arange(-6, 7, dtype=float)
    samples = np.stack([crop.sample(p[support]) for p in xyz], axis=-1).astype(float)
    ids = np.full(support.shape, -1, dtype=int)
    ids[support] = np.arange(len(samples))
    parts = []
    excluded = 0
    for loc, diff in zip((ids, ids.T), sampling_matrix(hole.shape, 8)):
        i, j = loc[:-1].ravel(), loc[1:].ravel()
        mat = diff[:, hole.ravel()]
        touch = np.diff(mat.indptr) > 0
        keep = touch & (i >= 0) & (j >= 0)
        excluded += int(touch.sum() - keep.sum())
        pairs = np.stack((samples[i[keep]], samples[j[keep]]))
        w, b = evidence(pairs, depths)[0]
        parts.append((mat[keep], w, b))
    weights = np.concatenate([p[1] for p in parts])
    if np.count_nonzero(weights > 1.) < 0.3 * len(weights):
        return base.copy(), excluded
    scale = max(1., float(weights.mean()))
    lhs = 0.005 * sparse.eye(int(hole.sum())) + 0.15 * system(hole).stiffness
    rhs = np.zeros(int(hole.sum()))
    for mat, w, b in parts:
        coeff = 1 / np.maximum(scale, 0.25 * w)
        lhs = lhs + mat.T @ sparse.diags(w * coeff) @ mat
        rhs += mat.T @ (b * coeff)
    step = spsolve(lhs.tocsc(), rhs)
    if np.linalg.norm(lhs @ step - rhs) > 1e-7 * max(1., np.linalg.norm(rhs)):
        raise ArithmeticError("Large residual")
    full = base.copy()
    full[hole] += (5 * np.tanh(step / 5))[:, None] * factor * n[hole]
    return base + 0.5 * (full - base), excluded


def recompute(c, guides, faces, args, known, original):
    from benchmark import scores
    from crossings import count_crossings
    from ct import Crop, LEVEL, jobs, needed
    from download import digest
    from solver import estimate
    preds, _ = estimate(c.source, c.missing, c.step, guides, controls=True)
    factor = 2**LEVEL[c.scroll]
    support = None
    blocks = set()
    methods = {"flow": preds["guided"], "mid_flow": preds["mid_elastic"]}
    for base in methods.values():
        paths, _ = rays(base, factor)
        required = needed(paths)
        absent = set()
        for key, f, _ in jobs(args.fresh_cache, c.scroll, required):
            if key not in known:
                absent.add(tuple(map(int, key.split("/")[-3:])))
            elif digest(f) != known[key]:
                raise ValueError("Bad CT checksum")
        blocks.update(required - absent)
        mask = coverage(paths, absent)
        support = mask if support is None else support & mask
    ct = Crop(args.fresh_cache, c.scroll, blocks)
    full, omitted = restricted(methods["flow"], c.missing, ct, np.ones_like(support), factor)
    check = scores(c, "flow", full)["mean_normal_um"]
    if omitted or abs(check - float(original["mean_normal_um"])) > 1e-4:
        raise ValueError("Unrestricted solve did not match original")
    for label, base in methods.items():
        xyz, excluded = restricted(base, c.missing, ct, support, factor)
        r = scores(c, label, xyz)
        yield dict(r, **count_crossings(xyz, c.missing, faces),
                   excluded_rays=int((~support).sum()), excluded_edges=excluded)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repair", "scanfit", "fresh-cache", "ct", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    args = p.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    sys.path[:0] = [str(args.repair.resolve()), str(args.scanfit.resolve())]
    from sampling import load_triplet
    from verify_output import indices
    verify_meshes(args)
    known = json.loads((args.scanfit / "scan-sha256.json").read_text())
    ref = {name: measurements(args.ct, name) for name in ("flow", "mid_flow")}
    rows = []
    for c in cases(args, fresh=True):
        if int(ref["mid_flow"][c.name]["missing_chunks"]):
            _, _, guides = load_triplet(args.fresh_cache, c.scroll, c.turn)
            faces = indices(args.fresh_cache, c.scroll, c.turn, c.step)
            rows.extend(recompute(c, guides, faces, args, known, ref["flow"][c.name]))
        else:
            for source in ref.values():
                r = source[c.name].copy()
                del r["missing_chunks"]
                rows.append(dict(r, excluded_rays=0, excluded_edges=0))
    if len(rows) != 84:
        raise ValueError("Expected 42 paired measurements")
    with args.out.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: f"{v:.8f}" if isinstance(v, (float, np.floating)) else v
                        for k, v in r.items()})
    for kinds in (("interior",), ("top", "bottom")):
        for method in ref:
            group = [r for r in rows if r["kind"] in kinds and r["method"] == method]
            print(kinds, method, len(group), "mean normal",
                  round(np.mean([float(r["mean_normal_um"]) for r in group]), 4),
                  ">100", sum(int(r["over100"]) for r in group),
                  "crossed", sum(int(r["cross_any"]) > 0 for r in group))


if __name__ == "__main__":
    main()
