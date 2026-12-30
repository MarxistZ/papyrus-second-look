"""Exploratory, offline comparisons using the same 13 CT samples per ray.

SPDX-License-Identifier: MIT
Copyright (c) 2026 Papyrus Second Look contributors.
Derived measurements: Vesuvius Challenge, CC BY-NC 4.0. See README.md.

No third-party tracer is invoked. All settings are fixed; this is a post-hoc
comparison because the original results have already been examined.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.sparse.linalg import spsolve

from geometry_controls import cases, measurements


def rays(proposal, factor):
    from ct import grid
    from solver import normals
    sites, _ = grid(proposal / factor, 8)
    n = normals(sites)
    return [sites + z * n for z in range(-6, 7)], n[::8, ::8]


def match(a, b):
    """Symmetric five-lag SSD. Compare the same central nine depths at every lag."""
    depths = np.arange(-4, 5)
    weights = np.exp(-0.5 * (depths / 2.65)**2)
    costs = []
    for shift in range(-2, 3):
        f = a[..., depths + 6] - b[..., depths + 6 + shift]
        r = b[..., depths + 6] - a[..., depths + 6 - shift]
        costs.append(((f*f + r*r) * weights).sum(axis=-1))
    cost = np.stack(costs, axis=-1).reshape(-1, 5)
    best = np.argmin(cost, axis=1)
    idx = np.arange(len(best))
    mid = best.clip(1, 3)
    left, low, right = (cost[idx, mid + step] for step in (-1, 0, 1))
    curvature = left + right - 2 * low
    unique = (cost == cost[idx, best, None]).sum(axis=1) == 1
    fraction = np.divide(0.5 * (left - right), curvature, out=np.zeros_like(low),
                         where=(best == mid) & (curvature > 0))
    return np.where(unique, best - 2 + fraction.clip(-0.5, 0.5), 0.)


def discrete(proposal, missing, sample, factor):
    """Change only the local shift measurement in Second Look's CT refinement."""
    from profile_flow import evidence, sampling_matrix
    from solver import system
    paths, normals = rays(proposal, factor)
    data = np.stack([sample(p) for p in paths], axis=-1).astype(float)
    smoothed = ndi.gaussian_filter1d(data, 0.85, axis=-1, mode="nearest")
    pairs = evidence(data, np.arange(-6, 7, dtype=float))
    matrices = [a[:, missing.ravel()] for a in sampling_matrix(missing.shape, 8)]
    support = np.concatenate([pair[0][np.diff(a.indptr) > 0] for pair, a in zip(pairs, matrices)])
    if np.count_nonzero(support > 1.) < 0.3 * len(support):
        return proposal.copy()
    scale = max(float(support.mean()), 1.)
    lhs = 0.15 * system(missing).stiffness + 0.005 * sparse.eye(int(missing.sum()))
    rhs = np.zeros(int(missing.sum()))
    for values, (strength, _), a in zip((smoothed, smoothed.swapaxes(0, 1)), pairs, matrices):
        w = strength / np.maximum(scale, 0.25 * strength)
        shift = match(values[:-1], values[1:])
        lhs = lhs + a.T @ sparse.diags(w) @ a
        rhs += a.T @ (w * shift)
    delta = spsolve(lhs.tocsc(), rhs)
    if np.linalg.norm(lhs @ delta - rhs) > 1e-7 * max(1., np.linalg.norm(rhs)):
        raise ArithmeticError("Large displacement equation residual")
    full = proposal.copy()
    full[missing] += (5 * np.tanh(delta / 5))[:, None] * factor * normals[missing]
    return proposal + 0.5 * (full - proposal)


def verify_meshes(args):
    from download import NAMES, digest, folder
    spec = json.loads((args.scanfit / "triplets.json").read_text())
    manifest = json.loads((args.scanfit / "mesh-sha256.json").read_text())
    for sc, meta in spec.items():
        for turn, prefix in meta["meshes"].items():
            for file in NAMES:
                if digest(folder(args.fresh_cache, sc, int(turn)) / file) != manifest[prefix + file]:
                    raise ValueError("Mesh checksum mismatch")


def run(args):
    from benchmark import scores
    from crossings import count_crossings
    from ct import Crop, LEVEL, jobs, needed
    from download import digest
    from profile_flow import refine
    from sampling import load_triplet
    from solver import estimate
    from verify_output import indices

    verify_meshes(args)
    checksums = json.loads((args.scanfit / "scan-sha256.json").read_text())
    reference = {k: measurements(args.scanfit / "fresh.csv", k)
                 for k in ("guided", "mid_elastic", "flow")}
    last = None
    checked = set()
    rows = []
    for c in cases(args, fresh=True):
        if last != (c.scroll, c.turn):
            last = c.scroll, c.turn
            _, _, guides = load_triplet(args.fresh_cache, *last)
            faces = indices(args.fresh_cache, *last, c.step)
        preds, _ = estimate(c.source, c.missing, c.step, guides, controls=True)
        factor = 2**LEVEL[c.scroll]
        for k in ("guided", "mid_elastic"):
            source = preds[k]
            chunks = needed(rays(source, factor)[0])
            required = list(jobs(args.fresh_cache, c.scroll, chunks))
            absent = sum(path not in checksums for path, _, _ in required)
            if absent and k == "guided":
                raise ValueError("Missing original scan data")
            if absent:
                rows.append(dict(case=c.name, scroll=c.scroll, turn=c.turn, kind=c.kind,
                                 method="mid_flow", missing_chunks=absent))
                continue
            for path, file, _ in required:
                if path not in checked:
                    if digest(file) != checksums[path]:
                        raise ValueError("Scan checksum mismatch")
                    checked.add(path)
            ct = Crop(args.fresh_cache, c.scroll, chunks)
            full, _ = refine(source, c.missing, ct.sample, factor=factor, penalty=.005, bend=.15)
            pred = source + 0.5 * (full - source)
            method = "flow" if k == "guided" else "mid_flow"
            fitted = {k: source, method: pred}
            if k == "guided":
                fitted["discrete_ssd"] = discrete(source, c.missing, ct.sample, factor)
            del ct
            for label, xyz in fitted.items():
                r = scores(c, label, xyz)
                if label in reference and abs(r["mean_normal_um"] -
                        float(reference[label][c.name]["mean_normal_um"])) > 1e-4:
                    raise ValueError(f"Original fit mismatch: {c.name} {label}")
                if label not in ("guided", "mid_elastic"):
                    r.update(count_crossings(xyz, c.missing, faces), missing_chunks=0)
                    if label == "flow" and r["cross_any"] != int(reference[label][c.name]["cross_any"]):
                        raise ValueError("Original crossing count mismatch")
                    rows.append(r)
    if len(rows) != 126:
        raise ValueError("Incomplete comparison")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repair", "scanfit", "fresh-cache", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    args = p.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    sys.path[:0] = [str(args.repair.resolve()), str(args.scanfit.resolve())]
    rows = run(args)
    with args.out.open("x", newline="") as f:
        fields = list(dict.fromkeys(k for r in rows for k in r))
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: f"{v:.8f}" if isinstance(v, (float, np.floating)) else v
                             for k, v in r.items()})
    for kinds in (("interior",), ("top", "bottom")):
        for method in ("flow", "discrete_ssd", "mid_flow"):
            group = [r for r in rows if r["kind"] in kinds and r["method"] == method and not r["missing_chunks"]]
            print(kinds, method, len(group), "measured",
                  round(np.mean([r["mean_normal_um"] for r in group]), 4) if group else None)


if __name__ == "__main__":
    main()
