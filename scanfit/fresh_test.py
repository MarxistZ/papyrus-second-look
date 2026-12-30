"""An offline follow-up with random locations on previously unused charts."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from fresh_data import SELECTED, ROOT, CAP, acquire
from benchmark import scores, write_csv
from crossings import count_crossings
from ct import Crop, LEVEL, grid, needed
from download import SCANS
from mesh import valid
from profile_flow import locked
from review import review
from sampling import Case, load_triplet
from solver import estimate
from verify_output import indices


def windows(chart, scroll, turn):
    """Select by validity and disjointness alone."""
    rng = np.random.default_rng(30261229 + 1000*int(scroll[-4:]) + turn)
    available = valid(chart)
    good = ndi.minimum_filter(available.astype("u1"), size=21, mode="constant") > 0
    n = 0
    for r, c in rng.permutation(np.argwhere(good)-10):
        region = np.s_[r:r+21, c:c+21]
        if not available[region].all():
            continue
        available[region] = False
        yield n, int(r), int(c), chart[region].copy()
        n += 1
        if n == 2:
            return
    raise ValueError(f"Too few windows: {scroll} w{turn:03}")


def locations(target, sc, turn, step):
    stride = SCANS[sc]["stride"]
    hole = np.pad(np.ones((13, 13), bool), 4)
    panel = np.ones((12, 21), bool)
    panel[:4] = False
    for idx, y, x, region in windows(target, sc, turn):
        yield Case(sc, turn, idx, "interior", y, x, stride, step, region, hole)
        yield Case(sc, turn, idx, "top", y, x, stride, step, region[:12][::-1].copy(), panel)
        yield Case(sc, turn, idx, "bottom", y+9, x, stride, step, region[9:].copy(), panel)


def requirements(scan, proposal):
    return needed([grid(proposal/(2**LEVEL[scan]), 8)[0]], margin=6.)


def predict(cache, audit):
    for sc, desc in SELECTED.items():
        for t in desc["targets"]:
            target, step, guides = load_triplet(cache, sc, t)
            faces = indices(cache, sc, t, step) if audit else None
            for c in locations(target, sc, t, step):
                # Recreate the masked chart anew for each case. Required chunks
                # depend on this masked prediction only.
                pred, status = estimate(c.source, c.missing, c.step, guides, controls=audit)
                yield c, pred, status, guides, faces
            del target, guides, faces


def plan(cache, save):
    coords = {s: set() for s in SELECTED}
    places = []
    for c, pred, status, _, _ in predict(cache, False):
        cir = requirements(c.scroll, pred["guided"])
        coords[c.scroll].update(cir)
        places.append(dict(case=c.name, row=c.row, col=c.col, chunks=len(cir), stride=c.stride))
    chunks = {key: sorted(value) for key, value in coords.items()}
    count = sum(map(len, chunks.values()))
    cost = count * 128**3
    mesh = sum(p.stat().st_size for p in cache.glob("*/*.tifxyz/*") if p.is_file())
    print("cases", len(places), "distinct chunks", count, "scan bytes", cost, "combined bytes", cost+mesh,
          "limit", CAP)
    if len(places) != 42 or cost+mesh > CAP:
        raise ValueError("Unexpected case count or budget. Do not subselect by results.")
    for name, data in (("chunks.json", chunks), ("windows.json", places)):
        path = ROOT / name
        text = json.dumps(data, indent=2)+"\n"
        if save:
            with path.open("x") as f:
                f.write(text)
        elif path.read_text() != text:
            raise ValueError("Plan mismatch: "+name)


def assess(c, candidate, guides, status, faces):
    tests = review(c.source, candidate, c.missing, c.step, guides, status)
    cross = count_crossings(candidate, c.missing, faces)
    return tests["hold"] or ("guide crossing" if cross["cross_any"] else ""), cross


def evaluate(cache):
    rows = []
    for c, pred, status, guides, faces in predict(cache, True):
        base = pred["guided"]
        factor = 2**LEVEL[c.scroll]
        ct = Crop(cache, c.scroll, requirements(c.scroll, base))
        flow, report = locked(base, c.missing, ct.sample, factor)
        del ct
        # The original veto remains binding, even if a refined surface might pass.
        hold, cross = assess(c, base, guides, status, faces)
        next_hold, next_cross = assess(c, flow, guides, status, faces)
        pred["flow"] = flow
        pred["half"] = .5*pred["elastic"]+.5*pred["mid_elastic"]
        values = {}
        for name in ("elastic", "mid_elastic", "half", "guided", "flow"):
            entry = scores(c, name, pred[name])
            if name == "guided":
                entry.update(**cross, original_hold=hold, local_hold=hold, eligible=not hold)
            elif name == "flow":
                entry.update(**next_cross, original_hold=hold, local_hold=next_hold,
                             eligible=not (hold or next_hold), **report)
            values[name] = round(float(entry["mean_normal_um"]), 2)
            rows.append(entry)
        print(c.name, values["guided"], values["flow"], report["status"],
              "held" if next_hold or hold else "review", flush=True)
    if len(rows) != 210:
        raise ValueError("Missing cases")
    return rows


def summarize(rows):
    for key, kinds in (("Interior", ["interior"]), ("Panel", ["top", "bottom"])):
        a = [r for r in rows if r["kind"] in kinds]
        print(key)
        for method in ("elastic", "mid_elastic", "half", "guided", "flow"):
            group = [q for q in a if q["method"] == method]
            print(method, len(group),
                  "normal and xyz", *(round(float(np.mean([q[k] for q in group])), 3)
                                      for k in ("mean_normal_um", "mean_xyz_um")),
                  "over100", sum(r["over100"] for r in group), "review",
                  sum(r["eligible"] for r in group) if "eligible" in group[0] else "not assessed")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path)
    p.add_argument("--record-plan", action="store_true")
    args = p.parse_args()
    acquire(args.cache, "mesh")
    plan(args.cache, args.record_plan)
    if args.record_plan:
        return
    if not args.out or args.out.exists():
        raise SystemExit("Select a new output CSV path")
    acquire(args.cache, "scan")
    rows = evaluate(args.cache)
    write_csv(args.out, rows)
    summarize(rows)


if __name__ == "__main__":
    main()
