"""Retrospective control: fit one global mix of the two elastic alternatives.

The coefficient minimizes equal-hole absolute normal loss on the original
development set only. No held-out value or risk decision enters the fit.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from benchmark import scores, write_csv
from download import SCANS
from sampling import load_triplet, sample
from solver import dot, estimate, normals
from summary import LARGE


def controls(cache, split):
    for sc, data in SCANS.items():
        for turn in data[split]:
            target, step, guides = load_triplet(cache, sc, turn)
            n = 60 if split == "dev" else 75
            for c in sample(target, step, sc, turn, n):
                if c.kind in LARGE:
                    pred, _ = estimate(c.source, c.missing, step, guides, controls=True)
                    yield c, pred["elastic"].astype(float), pred["mid_elastic"].astype(float)
            print(split, sc, turn, flush=True)


def calibrate(cache):
    # |a + alpha*b| = |b| * |alpha - (-a/b)|. Minimizer: weighted median.
    breakpoint, weight = [], []
    for c, x, y in controls(cache, "dev"):
        m = c.missing
        n = normals(c.xyz.astype(float))[m]
        a = dot((x-c.xyz)[m], n)
        b = dot((y-x)[m], n)
        ok = abs(b) > 1e-12
        breakpoint.extend((-a[ok]/b[ok]).tolist())
        weight.extend((abs(b[ok]) / m.sum()).tolist())
    order = np.argsort(breakpoint)
    total = np.cumsum(np.array(weight)[order])
    med = order[np.searchsorted(total, total[-1]/2)]
    return float(np.clip(breakpoint[med], 0., 1.))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--out", type=Path, default=Path("results"))
    arg = parser.parse_args()
    alpha = calibrate(arg.cache)
    arg.out.mkdir(parents=True, exist_ok=True)
    (arg.out / "blend.json").write_text(json.dumps({"midpoint_weight": alpha}) + "\n")
    rows = []
    for case, first, second in controls(arg.cache, "test"):
        for name, a in (("half", .5), ("blend", alpha)):
            mix = (first + a*(second-first)).astype(np.float32)
            rows.append(scores(case, name, mix))
    write_csv(arg.out / "blend.csv", rows)
