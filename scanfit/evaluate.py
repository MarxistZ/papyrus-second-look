"""Retrospective CT refinement on the frozen geometry study's original CT cases."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
REPAIR = ROOT.parent / "repair"
sys.path.insert(0, str(REPAIR))

from benchmark import scores, write_csv
from crossings import count_crossings
from ct import Crop, LEVEL, grid, needed
from ct_cases import worklist
from download import SCANS
from profile_flow import refine
from review import review
from solver import estimate
from verify_output import indices


def run(cache, splits):
    orig = {}
    with (REPAIR / "results/holdout.csv").open() as f:
        for row in csv.DictReader(f):
            if row["method"] == "guided":
                orig[row["case"]] = float(row["mean_normal_um"])
    rows = []
    for split in splits:
        for c, guides in worklist(cache, split):
            predictions, status = estimate(c.source, c.missing, c.step, guides)
            base = predictions["guided"]
            factor = 2**LEVEL[c.scroll]
            cover = needed([grid(base/factor, 8)[0]], margin=6)
            crop = Crop(cache, c.scroll, cover)
            flow, report = refine(base, c.missing, crop.sample, factor=factor)
            if not np.array_equal(flow[~c.missing].view("u4"), c.xyz[~c.missing].view("u4")):
                raise ValueError("Moved anchor")
            del crop
            faces = indices(cache, c.scroll, c.turn, c.step)
            current = {}
            earlier_hold = ""
            for method, data in [("guided", base), ("flow", flow)]:
                state = review(c.source, data, c.missing, c.step, guides, status)
                cross = count_crossings(data, c.missing, faces)
                here = state["hold"] or ("guide crossing" if cross["cross_any"] else "")
                if split == "natural":
                    stats = dict(case=c.name, scroll=c.scroll, method=method, kind=c.kind)
                else:
                    stats = scores(c, method, data)
                    if method == "guided" and abs(orig[c.name]-stats["mean_normal_um"]) > .01:
                        raise ValueError("Baseline changed")
                    current[method] = round(stats["mean_normal_um"], 3)
                source_hold = here if method == "guided" else earlier_hold
                rows.append(dict(**stats, **cross, split=split, chunks=len(cover), local_hold=here,
                                 original_hold=source_hold, eligible=not (source_hold or here),
                                 **(report if method == "flow" else {})))
                earlier_hold = source_hold
            print(c.name, current, report["status"], "held" if not rows[-1]["eligible"] else "review", flush=True)
            del faces
    return rows


def show(rows):
    for split, kind in (("test", "square"), ("test", "panel"), ("extra", "square")):
        sub = [row for row in rows if row["kind"] == kind and row["split"] == split]
        if not sub:
            continue
        first, last = sub[::2], sub[1::2]
        a, b = [np.array([x["mean_normal_um"] for x in group]) for group in (first, last)]
        print(split, kind, len(a), "N um", a.mean(), b.mean(), "gain", 1-b.mean()/a.mean(),
              "wins", int((b < a).sum()), "ties", int((b == a).sum()))
        for group in (first, last):
            print(group[0]["method"], "review", sum(x["eligible"] for x in group), "XYZ",
                  np.mean([x["mean_xyz_um"] for x in group]), ">100", sum(x["over100"] for x in group))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--split", choices=("test", "natural", "extra", "all"), default="all")
    a = p.parse_args()
    if a.out.exists():
        raise SystemExit("Pick a new CSV path")
    rows = run(a.cache, ["test", "extra", "natural"] if a.split == "all" else [a.split])
    write_csv(a.out, rows)
    show(rows)
