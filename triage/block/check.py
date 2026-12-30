"""Verify the compact one-block study from the released tables alone."""
from __future__ import annotations

from collections import Counter
import csv
import json
from pathlib import Path
import statistics

from block import orders

HERE = Path(__file__).resolve().parent
METHODS = ("iterations", "model", "block", "combined")


def rows(path):
    with path.open(newline="") as f:
        data = list(csv.DictReader(f))
    if len({r["case"] for r in data}) != len(data):
        raise ValueError("Duplicate case")
    return {r["case"]: r for r in data}


def check(root):
    schedule = rows(HERE/"schedule.csv")
    observed = rows(HERE/"scores.csv")
    old = rows(root/"triage/out_of_fold.csv")
    offered = {k: r for k, r in rows(root/"evidence/exports.csv").items() if r["decision"] == "REVIEW"}
    if not (schedule.keys() == observed.keys() == offered.keys() and len(offered) == 232):
        raise ValueError("Expected exactly the current 232 exports")
    plan = json.loads((HERE/"chunks.json").read_text())
    scans = json.loads((root/"repair/scans.json").read_text())
    keys = set()
    groups = {sc: [] for sc in scans}
    for name, r in observed.items():
        if any(r[k] != v for k, v in schedule[name].items()):
            raise ValueError("Schedule mismatch: "+name)
        sc, level = r["scroll"], int(r["level"])
        coords = [int(r[k]) for k in ("z", "y", "x")]
        if level != (2 if sc == "PHerc1667" else 0) or coords not in plan[sc]:
            raise ValueError("Changed CT level or key")
        keys.add(scans[sc]["ct"]+str(level)+"/"+"/".join(map(str, coords)))
        o = old[name]
        if (int(o["target"]) != (int(offered[name]["prior_over100"]) > 0) or o["offer"] != "True"
                or r["target"] != o["target"] or sc != o["scroll"] or r["sites"] != offered[name]["sites"]
                or not 1 <= int(r["count"]) <= int(r["sites"])
                or any(abs(float(o[k])-float(r[k])) > 1e-8 for k in ("learned", "iterations"))):
            raise ValueError("Old and new inputs disagree: "+name)
        value = float(r["support"]) if r["support"] else None
        if value is not None and not 0 <= value <= 1:
            raise ValueError("Invalid intensity rank")
        groups[sc].append(dict(case=name, support=value, target=int(r["target"]),
                               learned=float(o["learned"]), iterations=float(o["iterations"])))
    if (keys != set(json.loads((HERE/"scan-sha256.json").read_text())) or len(keys) != 232
            or sum(map(len, plan.values())) != 232):
        raise ValueError("Key manifest mismatch")
    combined = Counter()
    other = Counter()
    for sc, group in groups.items():
        orders(group)
        slots = (len(group)+3)//4
        counts = Counter(cases=len(group), positives=sum(r["target"] for r in group), slots=slots)
        for m in METHODS:
            key = m+"_rank"
            if any(int(observed[r["case"]][key]) != r[key] for r in group):
                raise ValueError("Rank mismatch: "+m)
            counts[m] = sum(r["target"] for r in group if r[key] <= slots)
        combined.update(counts)
        if sc != "PHerc0139":
            other.update(counts)
        print(sc, dict(counts), "no signal", sum(r["support"] is None for r in group),
              "median sites", statistics.median(int(observed[r["case"]]["count"]) for r in group))
        for m in ("block", "combined"):
            for label, sign in (("gained", True), ("lost", False)):
                names = sorted(r["case"] for r in group if r["target"]
                               and (r[m+"_rank"] <= slots) == sign and (r["model_rank"] <= slots) != sign)
                print(m, label, len(names), ", ".join(names))
    print("Other two scrolls:", dict(other))
    print("All three:", dict(combined))


if __name__ == "__main__":
    check(HERE.parents[1])
