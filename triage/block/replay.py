"""Plan or replay one small CT read per exported geometry proposal."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from block import choose, orders, support

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PLAN = "668a385086ae057f2fc2853b8e00c62e6ed4321eedbd8b9d095596c09c0e0b9c"


def table(rel):
    with (ROOT/rel).open(newline="") as f:
        return list(csv.DictReader(f))


def proposals(old):
    from ct import LEVEL
    from download import SCANS, digest, mesh_jobs
    from repair import fingerprint
    from sampling import load_triplet, sample
    from solver import estimate

    pins = json.loads((ROOT/"repair/sha256.json").read_text())
    for key, path, _ in mesh_jobs(old, "test"):
        if digest(path) != pins[key]:
            raise ValueError("Changed mesh: "+key)
    offers = {r["case"]: r for r in table("evidence/exports.csv") if r["decision"] == "REVIEW"}
    if len(offers) != 232:
        raise ValueError("Unexpected offer count")
    for sc, spec in SCANS.items():
        for turn in spec["test"]:
            target, step, guides = load_triplet(old, sc, turn)
            for case in sample(target, step, sc, turn, 75):
                if case.name not in offers:
                    continue
                fit = estimate(case.source, case.missing, step, guides)[0]["guided"]
                h, w = case.missing.shape
                whole = target.copy()
                whole[case.row:case.row+h, case.col:case.col+w] = fit
                if fingerprint(whole) != offers[case.name]["output_xyz_sha256"]:
                    raise ValueError("Recomputed coordinates changed: "+case.name)
                key, points = choose(fit[case.missing], 2**LEVEL[sc])
                if not key:
                    raise ValueError("No neighbourhood: "+case.name)
                yield dict(case=case.name, scroll=sc, turn=turn, level=LEVEL[sc],
                           sites=int(case.missing.sum()), count=len(points),
                           z=key[0], y=key[1], x=key[2]), points
            print(sc, turn, "checked", flush=True)


def schedule(rows):
    if len(rows) != 232 or len({r["case"] for r, _ in rows}) != 232:
        raise ValueError("Incomplete set of offers")
    keys = {s: sorted({(r["z"], r["y"], r["x"]) for r, _ in rows if r["scroll"] == s})
            for s in sorted({r["scroll"] for r, _ in rows})}
    return json.loads(json.dumps(keys))


def plan(rows, dest):
    from benchmark import write_csv
    keys = schedule(rows)
    dest.mkdir()
    write_csv(dest/"schedule.csv", [r for r, _ in rows])
    (dest/"chunks.json").write_text(json.dumps(keys, separators=(",", ":"))+"\n")
    print("Blocks", {s: len(ks) for s, ks in keys.items()}, "eligible sites",
          min(r["count"] for r, _ in rows), sum(r["count"] for r, _ in rows))


def replay(rows, cache, fetch, dest):
    from benchmark import write_csv
    from ct import jobs
    from fresh_data import acquire
    if schedule(rows) != json.loads((HERE/"chunks.json").read_text()):
        raise ValueError("CT schedule changed")
    if [{k: str(v) for k, v in r.items()} for r, _ in rows] != table(HERE/"schedule.csv"):
        raise ValueError("Changed block selection")
    acquire(cache, "scan", fetch=fetch, directory=HERE, cap=232*128**3)
    for row, sites in rows:
        key = row["z"], row["y"], row["x"]
        (_, block, _), = jobs(cache, row["scroll"], [key])
        raw = np.fromfile(block, np.uint8).reshape((128,)*3)
        row["support"] = support(raw, sites)
    # Only after scoring, join the frozen out-of-fold scores and labels.
    old = {r["case"]: r for r in table("triage/out_of_fold.csv")}
    for r, _ in rows:
        p = old[r["case"]]
        if r["scroll"] != p["scroll"] or p["offer"] != "True":
            raise ValueError("Incorrect original case")
        r.update(learned=float(p["learned"]), iterations=float(p["iterations"]), target=int(p["target"]))
    for sc in ("PHerc0139", "PHerc0172", "PHerc1667"):
        group = [r for r, _ in rows if r["scroll"] == sc]
        orders(group)
        slots = (len(group)+3)//4
        print(sc, "cases", len(group), "positive", sum(r["target"] for r in group),
              "slots", slots, "unmeasurable", sum(r["support"] is None for r in group))
        caught = {}
        for method in ("iterations", "model", "block", "combined"):
            caught[method] = {r["case"] for r in group if r["target"] and r[method+"_rank"] <= slots}
            print(method, len(caught[method]))
        for method in ("block", "combined"):
            print(method, "extra", sorted(caught[method]-caught["model"]),
                  "missed", sorted(caught["model"]-caught[method]))
    write_csv(dest, [r for r, _ in rows])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--old-cache", type=Path, required=True)
    parser.add_argument("--ct-cache", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--plan", action="store_true")
    parser.add_argument("--fetch", action="store_true")
    opt = parser.parse_args()
    if opt.out.exists() or opt.out.is_symlink():
        parser.error("Choose a new output")
    if sha256((HERE/"PLAN.md").read_bytes()).hexdigest() != PLAN:
        parser.error("Plan changed")
    ROOT = opt.root.resolve()
    sys.path[:0] = [str(ROOT/"repair"), str(ROOT/"scanfit")]
    if opt.plan:
        if opt.fetch or opt.ct_cache:
            parser.error("The planner does not read CT")
        plan(list(proposals(opt.old_cache)), opt.out)
    elif opt.ct_cache:
        replay(list(proposals(opt.old_cache)), opt.ct_cache, opt.fetch, opt.out)
    else:
        parser.error("Use --plan or specify --ct-cache")
