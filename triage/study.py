"""Frozen leave-one-scroll-out evaluation of a proposal review queue."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from priority import FEATURES, HERE, features, score

INPUTS = {
    "holdout.csv": "783d2de5c5430dac1b8551329ec0f07589a57e39a47a60283c3959275cada853",
    "crossings.csv": "3cac1059ce2db7a1ec953ea23e08b1fae0b7632ea9f630e22ea7e622e728d661",
}
EXTENDED_CROSSINGS = "5410d9fbaf9934eedcfbbf3518e796ea2c21918dfbc89a062b8343cf563b9300"
POLICIES = ("learned", "weak_guide", "angle", "edge", "iterations")
TYPES = {"square": 529, "strip": 341, "oblique": 497}


def read(path):
    raw = path.read_bytes()
    if path.name == "crossings.csv" and sha256(raw).hexdigest() == EXTENDED_CROSSINGS:
        # The final repair release includes an additional 50:50 control.
        # Check that deleting just its 900 rows recovers the frozen bytes.
        raw = b"".join(line for line in raw.splitlines(keepends=True)
                       if line.split(b",", 5)[4] != b"half")
    if sha256(raw).hexdigest() != INPUTS[path.name]:
        raise ValueError(f"Snapshot changed: {path.name}")
    data = {}
    for r in csv.DictReader(raw.decode("utf-8").splitlines(keepends=True)):
        if r["method"] != "guided" or r["kind"] not in TYPES:
            continue
        if r["case"] in data:
            raise ValueError("Duplicate case")
        data[r["case"]] = r
    return data


def examples(folder):
    rows = read(folder/"holdout.csv")
    veto = read(folder/"crossings.csv")
    if set(rows) != set(veto) or len(rows) != 540:
        raise ValueError("Expected 540 matched cases")
    samples = []
    for name, r in sorted(rows.items()):
        v = veto[name]
        if (r["scroll"] != v["scroll"] or r["kind"] != v["kind"]
                or int(r["n"]) != TYPES[r["kind"]] or v["offer"] not in ("True", "False")):
            raise ValueError(name)
        offered = v["offer"] == "True"
        if offered != (not r["hold"] and int(v["cross_any"]) == 0):
            raise ValueError("Unexpected change to the veto")
        xs = features({**r, "sites": r["n"]})
        target = int(int(r["over100"]) > 0)
        if target != int(float(r["max_normal_um"]) > 100):
            raise ValueError("Inconsistent label")
        samples.append({"case": name, "scroll": r["scroll"], "turn": r["turn"],
                        "offer": offered, "x": xs, "target": target})
    if Counter(s["scroll"] for s in samples) != {"PHerc0139": 180, "PHerc0172": 180, "PHerc1667": 180}:
        raise ValueError("Unexpected split")
    return samples


def fit(rows):
    x = np.array([r["x"] for r in rows])
    y = np.array([r["target"] for r in rows], dtype=float)
    mu, sigma = x.mean(axis=0), x.std(axis=0)
    sigma[sigma < 1e-8] = 1
    a = np.c_[np.ones(len(rows)), np.clip((x-mu)/sigma, -4, 4)]
    penalty = np.diag([0.] + [6.]*x.shape[1])
    w = np.zeros(a.shape[1])
    def objective(w):
        logits = a@w
        return np.sum(np.logaddexp(0., logits) - y*logits) + .5*w@penalty@w
    for _ in range(80):
        p = 1./(1. + np.exp(-a@w))
        gradient = a.T@(p-y) + penalty@w
        if np.max(np.abs(gradient)) < 1e-7:
            break
        h = (a.T * (p*(1-p)))@a + penalty
        step = np.linalg.solve(h, gradient)
        rate = 1.
        while objective(w-rate*step) > objective(w)+1e-11:
            rate *= .5
            if rate < 1e-8:
                raise ArithmeticError("Line search failed")
        w -= rate*step
    else:
        raise ArithmeticError("Model did not converge")
    return {"features": list(FEATURES), "mean": mu.tolist(), "scale": sigma.tolist(),
            "min": x.min(axis=0).tolist(), "max": x.max(axis=0).tolist(),
            "intercept": float(w[0]), "coef": w[1:].tolist(), "train_n": len(rows),
            "training_scrolls": sorted({r["scroll"] for r in rows})}


def evaluate(rows):
    records = []
    for sc in sorted({r["scroll"] for r in rows}):
        train = [r for r in rows if r["scroll"] != sc]
        test = [r for r in rows if r["scroll"] == sc]
        model = fit(train)
        if sc in model["training_scrolls"] or len(train) != 360 or len(test) != 180:
            raise ValueError("Contaminated fold")
        for r in test:
            xs = r["x"]
            records.append({**{k: v for k, v in r.items() if k != "x"},
                            "learned": round(score(model, xs)[0], 9),
                            "weak_guide": round(xs[6], 9), "angle": round(xs[5], 9),
                            "edge": round(max(xs[3], xs[4]), 9), "iterations": round(xs[1], 9)})
    return records


def summary(group):
    n = len(group)
    positives = sum(r["target"] for r in group)
    k = math.ceil(n/4)
    result = {"n": n, "flagged": k, "positives": positives,
              "random_expected": round(k*positives/n, 6)}
    for policy in POLICIES:
        order = sorted(group, key=lambda r: (-r[policy], r["case"]))
        pos = [r[policy] for r in order if r["target"]]
        neg = [r[policy] for r in order if not r["target"]]
        wins = sum((x > y) + .5*(x == y) for x in pos for y in neg)
        result[policy] = {"captured": sum(r["target"] for r in order[:k]),
                          "auc": round(wins/(len(pos)*len(neg)), 6) if pos and neg else None}
    return result


def aggregate(rows):
    parts = {sc: summary([r for r in rows if r["scroll"] == sc])
             for sc in sorted({r["scroll"] for r in rows})}
    total = {k: round(sum(d[k] for d in parts.values()), 5) for k in
             ("n", "flagged", "positives", "random_expected")}
    for policy in POLICIES:
        auc = [d[policy]["auc"] for d in parts.values() if d[policy]["auc"] is not None]
        total[policy] = {"captured": sum(d[policy]["captured"] for d in parts.values()),
                         "macro_auc": round(sum(auc)/len(auc), 5)}
    return {"total": total, "by_scroll": parts}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    path = HERE.parent/"repair/results"
    cli.add_argument("--input", type=Path, default=path if path.exists() else HERE.parent/"scroll/release/results")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    rows = examples(args.input)
    records = evaluate(rows)
    model = fit(rows)
    results = {"offered": aggregate([r for r in records if r["offer"]]),
               "all": aggregate(records)}
    print(json.dumps({k: v["total"] for k, v in results.items()}, indent=2))
    if args.write:
        with (HERE/"out_of_fold.csv").open("w", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)
        for path, value in [("model.json", model), ("metrics.json", results)]:
            (HERE/path).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    else:
        if json.loads((HERE/"metrics.json").read_text()) != results:
            raise ValueError("Results changed")
        expected = json.loads((HERE/"model.json").read_text())
        for r in rows:
            if abs(score(expected, r["x"])[0]-score(model, r["x"])[0]) > 1e-6:
                raise ValueError("Model changed")
        with (HERE/"out_of_fold.csv").open(newline="") as file:
            stored = list(csv.DictReader(file))
        if len(stored) != len(records):
            raise ValueError("Missing predictions")
        for old, new in zip(stored, records):
            if any(str(v) != old[k] and (k not in POLICIES or abs(float(old[k])-v) > 1e-6)
                   for k, v in new.items()):
                raise ValueError("Prediction mismatch")
        print("Matched all scores and measurements.")


if __name__ == "__main__":
    main()
