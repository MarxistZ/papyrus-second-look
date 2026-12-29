"""Secondary check on real guide triangles. Does not change any solver output."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from benchmark import scores, write_csv
from crossings import GuideFaces, count_crossings
from download import SCANS, folder
from mesh import read
from regions import cases
from review import review
from sampling import load_triplet, sample
from solver import estimate


def area_cm2(case):
    """One quarter of each incident quad area per withheld vertex."""
    x = case.xyz.astype(float)
    m = case.missing.astype(float)
    a, b, c, d = x[:-1, :-1], x[1:, :-1], x[1:, 1:], x[:-1, 1:]
    weight = (m[:-1, :-1] + m[1:, :-1] + m[1:, 1:] + m[:-1, 1:]) / 4
    area = .5 * (np.linalg.norm(np.cross(b-a, c-a), axis=-1)
                 + np.linalg.norm(np.cross(c-a, d-a), axis=-1))
    return float((weight * area).sum() * (SCANS[case.scroll]["pitch_um"] / 10000)**2)


def indices(cache, scroll, turn, step):
    stride = SCANS[scroll]["stride"]
    return [GuideFaces(read(folder(cache, scroll, t))[0][::stride, ::stride], step)
            for t in (turn - 1, turn + 1)]


def check(case, guides, faces, prior):
    outputs, info = estimate(case.source, case.missing, case.step, guides, controls=True)
    decision = review(case.source, outputs["guided"], case.missing, case.step, guides, info)
    outputs["original"] = case.xyz
    outputs["half"] = .5 * outputs["elastic"] + .5 * outputs["mid_elastic"]
    area = area_cm2(case)
    for name in ("original", "plate", "elastic", "mid_elastic", "half", "guided"):
        value = outputs[name]
        try:
            checked = count_crossings(value, case.missing, faces)
        except ValueError as error:
            checked = {"quads": "", "cross_ac": "", "cross_bd": "", "cross_any": "", "cross_all": "",
                       "exception": str(error)}
        if name not in ("original", "half") and prior is not None:
            frozen = prior[(case.name, name)]
            error = scores(case, name, value)["mean_normal_um"]
            if abs(error - float(frozen["mean_normal_um"])) > .01 or decision["hold"] != frozen["hold"]:
                raise ValueError(f"Readback mismatch: {case.name} {name}")
        row = {"case": case.name, "scroll": case.scroll, "turn": case.turn, "kind": case.kind,
               "method": name, "masked_area_cm2": area, **checked}
        if name == "guided":
            row["initial_hold"] = decision["hold"]
            row["offer"] = not decision["hold"] and checked["cross_any"] == 0
        yield row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument("--holdout", type=Path, required=True)
    p.add_argument("--out", type=Path, default=Path("results"))
    opt = p.parse_args()
    natural = []
    for case, guides in cases(opt.cache, "natural"):
        faces = indices(opt.cache, case.scroll, case.turn, case.step)
        natural.extend(check(case, guides, faces, None))
    write_csv(opt.out / "natural_crossings.csv", natural)
    with opt.holdout.open() as f:
        prior = {(r["case"], r["method"]): r for r in csv.DictReader(f)}
    rows = []
    for scroll, info in SCANS.items():
        for turn in info["test"]:
            target, step, guides = load_triplet(opt.cache, scroll, turn)
            faces = indices(opt.cache, scroll, turn, step)
            for case in sample(target, step, scroll, turn, 75):
                rows.extend(check(case, guides, faces, prior))
            print(scroll, turn, len(rows), flush=True)
            del guides, faces
    write_csv(opt.out / "crossings.csv", rows)


if __name__ == "__main__":
    main()
