"""Compare two full geometry runs by case, including holds. Only --priorities needs NumPy."""
import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import fmean, median
import sys

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "repair/results"
REPEAT = HERE / "linux-arm64"
LARGE = {"square", "strip", "oblique"}
TABLES = {"holdout.csv", "blend.csv", "blend.json", "crossings.csv", "natural_crossings.csv", "exports.csv",
          "coordinates.csv"}


def indexed(path, count):
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    result = {(r["case"], r.get("method")): r for r in rows}
    if len(result) != count or len(rows) != count:
        raise ValueError(f"{path.name}: missing or duplicate rows")
    return result


def pair(path, name, count, fields):
    old = indexed((HERE if name == "exports.csv" else ORIGINAL) / name, count)
    new = indexed(path / name, count)
    if old.keys() != new.keys():
        raise ValueError(f"{name}: mismatched trials")
    for key, r in old.items():
        for k in fields.split():
            if r[k] != new[key][k]:
                raise ValueError(f"{name}: {key} differs in {k}")
    return old, new


def measurement(r, key):
    x = float(r[key])
    if not math.isfinite(x) or x < 0:
        raise ValueError(f"Invalid {key} for {r['case']}")
    return x


def priority_check(new, exports):
    """Keep each original training fold fixed. Swap only the measured test features and labels."""
    sys.path.insert(0, str(HERE.parent/"triage"))
    from priority import features
    from study import aggregate, evaluate, examples, POLICIES

    train = examples(ORIGINAL)
    common = {case for (case, _), row in exports[0].items()
              if row["decision"] == exports[1][case, None]["decision"] == "REVIEW"}
    baseline = [r for r in evaluate(train) if r["case"] in common]
    with (HERE.parent/"triage/out_of_fold.csv").open(newline="") as f:
        stored = {r["case"]: r for r in csv.DictReader(f)}
    if any(abs(r[k]-float(stored[r["case"]][k])) > 1e-6 for r in baseline for k in POLICIES):
        raise ValueError("Original out-of-fold scores changed")
    scrolls = sorted({r["scroll"] for r in train})
    rerun = []
    for sc in scrolls:
        fold = []
        for row in train:
            if row["scroll"] == sc:
                local = new[row["case"], "guided"]
                row = {**row, "x": features({**local, "sites": local["n"]}),
                       "target": int(int(local["over100"]) > 0)}
            fold.append(row)
        rerun.extend(r for r in evaluate(fold) if r["scroll"] == sc and r["case"] in common)

    def head(rows, policy):
        selected = set()
        for sc in scrolls:
            part = sorted((r for r in rows if r["scroll"] == sc), key=lambda r: (-r[policy], r["case"]))
            selected.update(r["case"] for r in part[:math.ceil(len(part)/4)])
        return selected

    print("Original priority measures:", aggregate(baseline)["total"])
    print("Rerun priority measures:", aggregate(rerun)["total"])
    for policy in POLICIES:
        first, second = head(baseline, policy), head(rerun, policy)
        print(policy, "common:", len(first & second), "removed:", sorted(first-second), "added:", sorted(second-first))


def compare(path, priorities=False):
    for src in (ORIGINAL, path):
        weight = json.loads((src/"blend.json").read_text())["midpoint_weight"]
        if not 0 <= weight <= 1:
            raise ValueError("Invalid calibrated control weight")
        print("Development-fitted midpoint weight:", weight)
    positions = "scroll turn kind row col stride n"
    old, new = pair(path, "holdout.csv", 6840, positions)
    halves = pair(path, "blend.csv", 1080, positions)
    for table, fits in zip((old, new), halves):
        for (case, method), row in fits.items():
            if any(table[case, "guided"][k] != row[k] for k in positions.split()):
                raise ValueError("Control position changed: "+case)
        table.update(fits)
    guide = pair(path, "crossings.csv", 5400, "scroll turn kind quads")
    natural = pair(path, "natural_crossings.csv", 18, "scroll turn kind quads")
    exports = pair(path, "exports.csv", 233, "scroll turn kind stride sites prior_mean_normal_um prior_over100")
    all_cases = [k for k in old if k[1] == "guided"]
    large = [k for k in all_cases if old[k]["kind"] in LARGE]
    if len(all_cases) != 900 or len(large) != 540:
        raise ValueError("Unexpected case counts")
    print("Case means in µm: baseline, rerun, median and maximum absolute paired change, case at maximum")
    for label, keys in (("large", large), ("small", [k for k in all_cases if old[k]["kind"] == "small"]),
                        ("panel", [k for k in all_cases if old[k]["kind"] == "panel"])):
        for method in sorted({m for (c, m) in old if c == keys[0][0]}):
            a, b = [[measurement(table[c, method], "mean_normal_um") for c, _ in keys] for table in (old, new)]
            delta = [abs(x-y) for x, y in zip(a, b)]
            print(label, method, len(keys), *(f"{v:.6f}" for v in (fmean(a), fmean(b), median(delta), max(delta))),
                  keys[delta.index(max(delta))][0] if max(delta) else "—")
    for label, scores, crosses in zip(("Baseline", "Rerun"), (old, new), guide):
        for k in all_cases:
            c = crosses[k]
            if (scores[k]["hold"] != c["initial_hold"] or
                    str(not c["initial_hold"] and int(c["cross_any"]) == 0) != c["offer"]):
                raise ValueError("Inconsistent offer: "+k[0])
        print(label, "large: over-100 sites, guided crosses, original guide-screen offers, wins over 50:50:",
              sum(int(scores[k]["over100"]) for k in large), sum(int(crosses[k]["cross_any"]) for k in large),
              sum(crosses[k]["offer"] == "True" for k in large),
              sum(float(scores[k]["mean_normal_um"]) < float(scores[k[0], "half"]["mean_normal_um"]) for k in large))
    for key in ("guided_nit", "guided_ok", "hold", "over100", "flips_ref"):
        print("Changed large cases:", key, sum(old[k][key] != new[k][key] for k in large))
    for key in ("cross_any", "offer"):
        print("Changed guide checks:", key, [c for c, m in large if guide[0][c, m][key] != guide[1][c, m][key]])
    print("Changed guide-screen offers across all 900 windows:",
          sum(guide[0][k]["offer"] != guide[1][k]["offer"] for k in all_cases))
    print("Development conflict crossing-count differences:",
          [k for k in natural[0] if natural[0][k]["cross_any"] != natural[1][k]["cross_any"]])
    if {c for c, _ in exports[0]} != {c for c, m in large if guide[0][c, m]["offer"] == "True"}:
        raise ValueError("Wrong set of original offers")
    for (case, _), row in exports[1].items():
        for key in ("mean_normal_um", "mean_xyz_um", "over100", "flips_ref"):
            if row["local_"+key] != new[case, "guided"][key]:
                raise ValueError(f"Local fit and local benchmark differ: {case} {key}")
        written = row["decision"] == "REVIEW"
        if (row["decision"] not in ("HOLD", "REVIEW") or written != bool(row["output_xyz_sha256"])
                or written == bool(row["hold"]) or written != (int(row["target_cross"]) == 0)):
            raise ValueError("Unexpected export record: "+case)
    for key in ("decision", "target_cross", "output_xyz_sha256"):
        print("Changed export records:", key, sum(r[key] != exports[1][k][key] for k, r in exports[0].items()))
    review = [r for r in exports[1].values() if r["decision"] == "REVIEW"]
    print("Rerun: review copies, sites, cases with an error over 100 µm:",
          len(review), sum(int(r["sites"]) for r in review), sum(int(r["local_over100"]) > 0 for r in review))
    if priorities:
        priority_check(new, exports)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, nargs="?", help="Directory with the new tables; default: recorded Linux rerun")
    p.add_argument("--priorities", action="store_true", help="Also compare the inspection order on common copies")
    args = p.parse_args()
    if args.directory is None:
        run = json.loads((REPEAT/"run.json").read_text())
        pins = run["sha256"]
        sources = {"export_check_sha256": HERE/"export_check.py",
                   "coordinate_drift_sha256": HERE/"coordinate_drift.py",
                   "protocol_manifest_sha256": ORIGINAL.parent/"protocol.sha256",
                   "data_manifest_sha256": ORIGINAL.parent/"sha256.json"}
        if pins.keys() != TABLES or any(sha256(p.read_bytes()).hexdigest() != run[k] for k, p in sources.items()):
            raise ValueError("Incomplete rerun or different measurement code or inputs")
        for name, expected in pins.items():
            if sha256((REPEAT/name).read_bytes()).hexdigest() != expected:
                raise ValueError("Recorded result changed: "+name)
    compare(args.directory or REPEAT, args.priorities)
