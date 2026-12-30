"""Measure pointwise differences between two runs of the same masked fit."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"repair"))
from benchmark import scores
from download import SCANS
from sampling import load_triplet, sample, shape
from solver import estimate


def schedule(path):
    with path.open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["method"] == "guided"]
    cases = {r["case"]: r for r in rows}
    if len(rows) != 900 or len(cases) != 900:
        raise ValueError("Expected one guided row per window")
    return cases


def predict(cache, holdout, out):
    recorded = schedule(holdout)
    arrays = {}
    for sc, spec in SCANS.items():
        for turn in spec["test"]:
            grid, step, guides = load_triplet(cache, sc, turn)
            for c in sample(grid, step, sc, turn, 75):
                result = estimate(c.source, c.missing, step, guides)[0]["guided"]
                actual = scores(c, "guided", result)
                row = recorded[c.name]
                for field in ("scroll", "turn", "kind", "row", "col", "stride", "n", "over100", "flips_ref"):
                    if str(actual[field]) != row[field]:
                        raise ValueError(f"{c.name}: different {field}")
                for field in ("mean_normal_um", "max_normal_um", "mean_xyz_um"):
                    if f"{actual[field]:.8f}" != row[field]:
                        raise ValueError(f"{c.name}: use the holdout table generated on this machine ({field})")
                arrays[c.name] = np.asarray(result[c.missing], dtype="<f4")
            print(sc, turn, len(arrays), flush=True)
    if arrays.keys() != recorded.keys():
        raise ValueError("Unexpected window schedule")
    with out.open("xb") as f:
        np.savez(f, **arrays)


def differences(first, second):
    cases = schedule(ROOT/"repair/results/holdout.csv")
    for data in (first, second):
        if len(data.files) != len(cases) or set(data.files) != cases.keys():
            raise ValueError("Mismatched case lists")
    for case, row in cases.items():
        a, b = first[case], second[case]
        m = shape(row["kind"])
        for data in (a, b):
            if data.shape != (int(m.sum()), 3) or data.dtype != "<f4" or not np.isfinite(data).all():
                raise ValueError("Unexpected prediction array: "+case)
        changed = (a.view("<u4") != b.view("<u4")).any(axis=1)
        distance = np.linalg.norm(a.astype(float) - b.astype(float), axis=1) * SCANS[row["scroll"]]["pitch_um"]
        i, j = np.argwhere(m)[distance.argmax()]
        yield dict(case=case, kind=row["kind"], n=len(a), changed=int(changed.sum()),
                   mean_um=f"{distance.mean():.8f}", max_um=f"{distance.max():.8f}",
                   max_row=int(row["row"])+int(i), max_col=int(row["col"])+int(j), stride=row["stride"],
                   first_sha256=sha256(a.tobytes()).hexdigest(), second_sha256=sha256(b.tobytes()).hexdigest())


def report(rows):
    for label, kinds in (("large", {"square", "strip", "oblique"}), ("small", {"small"}), ("panel", {"panel"})):
        part = [r for r in rows if r["kind"] in kinds]
        n = sum(int(r["n"]) for r in part)
        mean = sum(int(r["n"])*float(r["mean_um"]) for r in part)/n
        worst = max(part, key=lambda r: float(r["max_um"]))
        print(label, "changed / total:", sum(int(r["changed"]) for r in part), "/", n,
              f"site-weighted mean XYZ change: {mean:.6f} µm; max:", worst["max_um"], "µm",
              worst["case"], "evaluation row, column:", worst["max_row"], worst["max_col"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    create = modes.add_parser("predict", help="Save predicted sites only, in row-major mask order")
    create.add_argument("--cache", type=Path, required=True)
    create.add_argument("--holdout", type=Path, required=True)
    create.add_argument("--out", type=Path, required=True)
    compare = modes.add_parser("compare", help="Pair the two prediction archives by case name")
    compare.add_argument("first", type=Path)
    compare.add_argument("second", type=Path)
    compare.add_argument("--out", type=Path, required=True)
    modes.add_parser("report", help="Summarize the recorded pointwise comparison")
    opt = parser.parse_args()
    if opt.mode == "predict":
        predict(opt.cache, opt.holdout, opt.out)
    elif opt.mode == "compare":
        with np.load(opt.first, allow_pickle=False) as a, np.load(opt.second, allow_pickle=False) as b:
            rows = list(differences(a, b))
        with opt.out.open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        report(rows)
    else:
        with (ROOT/"evidence/linux-arm64/coordinates.csv").open(newline="") as f:
            report(list(csv.DictReader(f)))
