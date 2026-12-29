"""Blind all missing positions, run each method, then score against the saved mesh."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path

import numpy as np

from baselines import hermite, vc_objective
from download import SCANS
from review import geometry, review
from sampling import load_triplet, sample
from solver import dot, estimate, normals


def compare(source, m, step, guides, include_vc=True):
    pred, run = estimate(source, m, step, guides, controls=True)
    run.update(review(source, pred["guided"], m, step, guides, run))
    if not (m[[0, -1]].any() or m[:, [0, -1]].any()):
        pred["hermite"] = hermite(source, m).astype(np.float32)
        if include_vc:
            result, run["vc_nit"], run["vc_ok"] = vc_objective(source, m, step, maxiter=5000)
            pred["vc"] = result.astype(np.float32)
    return pred, run


def scores(case, method, pred):
    pitch = SCANS[case.scroll]["pitch_um"]
    ref = case.xyz.astype(float)
    m = case.missing
    if not np.array_equal(pred[~m], case.xyz[~m]) or not np.isfinite(pred).all():
        raise ValueError(f"{method}: changed anchor or nonfinite coordinate")
    diff = (pred[m] - ref[m]) * pitch
    err = abs(dot(diff, normals(ref)[m]))
    xyz = np.linalg.norm(diff, axis=1)
    geom = geometry(pred, ref, m, case.step)
    return {"case": case.name, "scroll": case.scroll, "turn": case.turn,
            "kind": case.kind, "row": case.row, "col": case.col, "stride": case.stride,
            "method": method, "n": int(m.sum()), "mean_normal_um": err.mean(),
            "p95_normal_um": np.percentile(err, 95), "max_normal_um": err.max(),
            "mean_xyz_um": xyz.mean(), "mse_xyz_um2": np.mean(xyz**2),
            "over50": int((err > 50).sum()), "over100": int((err > 100).sum()),
            "over150": int((err > 150).sum()), "flips_ref": geom["reversals"],
            "short": geom["min_edge"], "long": geom["max_edge"]}


def trial(job):
    cache, scroll, turn, count, include_vc = job
    grid, step, guides = load_triplet(cache, scroll, turn)
    rows = []
    for case in sample(grid, step, scroll, turn, count):
        pred, run = compare(case.source, case.missing, step, guides, include_vc)
        for method, surface in pred.items():
            rows.append({**scores(case, method, surface), **run})
    if len({r["case"] for r in rows}) != count:
        raise ValueError("Insufficient non-overlapping cases")
    print(f"{scroll} w{turn:03}: {count} cases", flush=True)
    return rows


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    names = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=names)
        w.writeheader()
        for row in rows:
            w.writerow({k: f"{v:.8f}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--split", choices=["dev", "test"], default="test")
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=1)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--skip-vc", action="store_true", help="Only for quick development")
    args = parser.parse_args()
    count = 75 if args.split == "test" else 60
    jobs = [(args.cache, sc, t, count, not args.skip_vc) for sc, v in SCANS.items() for t in v[args.split]]
    with ProcessPoolExecutor(args.workers) as pool:
        rows = [r for batch in pool.map(trial, jobs) for r in batch]
    write_csv(args.output, rows)


if __name__ == "__main__":
    main()
