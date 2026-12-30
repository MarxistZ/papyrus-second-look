"""Rebuild the four-direction result tables with the Python standard library."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "directions"
METHODS = {"elastic": "Elastic", "elastic_ct": "Elastic + CT",
           "mid_elastic": "Midpoint", "mid_elastic_ct": "Midpoint + CT",
           "guided": "Rim", "flow": "Rim + CT"}
KINDS = ("bottom", "top", "right", "left", "square", "strip")


def cases(path):
    plan = json.loads((DATA/"windows.json").read_text())
    if len(plan) != 54 or len({r["case"] for r in plan}) != 54:
        raise ValueError("Incomplete location plan")
    result = {r["case"]: {} for r in plan}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            m = row["method"]
            group = result[row["case"]]
            if m in group or m not in METHODS:
                raise ValueError("Unexpected method or duplicate result")
            group[m] = row
    regions = {}
    for i, point in enumerate(plan):
        key = point["case"]
        group = result[key]
        if group.keys() != METHODS.keys():
            raise ValueError("Incomplete method set")
        sc, turn, index, kind = key.split("_")
        if kind != KINDS[i % 6] or int(index) != i % 6:
            raise ValueError("Unexpected order")
        y, x = point["row"], point["col"]
        positions = regions.setdefault((sc, turn), [])
        if any(abs(y-r) < 21 and abs(x-c) < 21 for r, c in positions):
            raise ValueError("Overlapping windows")
        positions.append((y, x))
        sites = {"square": 169, "strip": 97}.get(kind, 168)
        for m, r in group.items():
            if ((r["scroll"], int(r["turn"]), r["kind"], int(r["row"]), int(r["col"]), int(r["n"]))
                    != (sc, int(turn[1:]), kind, y, x, sites)):
                raise ValueError("Mismatched rows")
            if not all(isfinite(float(r[k])) and float(r[k]) >= 0 for k in
                       ("mean_normal_um", "mean_xyz_um", "over100", "flips_ref", "cross_any")):
                raise ValueError("Invalid measurement")
            if m in ("guided", "flow"):
                prior = group["guided"]["local_hold"]
                if (r["original_hold"] != prior or r["eligible"] != str(not (prior or r["local_hold"]))
                        or (int(r["cross_any"]) and not r["local_hold"])):
                    raise ValueError("Inconsistent review decision")
            elif r["eligible"]:
                raise ValueError("A control has a review decision")
    if len(regions) != 9 or any(len(v) != 6 for v in regions.values()):
        raise ValueError("Unexpected turn selection")
    return list(result.values())


def metric(group, method, field="mean_normal_um"):
    return mean(float(g[method][field]) for g in group)


def total(group, method, field):
    return sum(int(g[method][field]) for g in group)


def line(group, label):
    fields = [label, len(group)]
    for method in ("guided", "flow", "mid_elastic_ct", "elastic_ct"):
        fields.append(f"{metric(group, method):.2f}")
    for method in ("guided", "mid_elastic_ct"):
        fields.append(sum(float(g["flow"]["mean_normal_um"]) < float(g[method]["mean_normal_um"])
                          for g in group))
    fields.append(sum(g["flow"]["eligible"] == "True" for g in group))
    return "| " + " | ".join(map(str, fields)) + " |"


def section(group, title, kinds):
    group = [g for g in group if g["flow"]["kind"] in kinds]
    sub = [g for g in group if g["flow"]["eligible"] == "True"]
    held = sum(bool(g["flow"]["original_hold"]) for g in group)
    held_ct = sum(bool(g["flow"]["local_hold"]) for g in group)
    lines = [
        f"## {title}", "",
        f"**{len(group)} windows · {total(group, 'flow', 'n'):,} hidden sites.** "
        f"Initial vetoes: {held}. Vetoes when checking the adjusted surface alone: {held_ct}. "
        f"Held at either stage: {len(group)-len(sub)}.", "",
        "| Start and input | Normal | XYZ | >100 | Flips | AC | BD | Any / all | Touched | Cases crossing | Unconverged |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for m, name in METHODS.items():
        fields = [name, f"{metric(group, m):.3f}", f"{metric(group, m, 'mean_xyz_um'):.3f}"]
        fields.extend(total(group, m, k) for k in ("over100", "flips_ref", "cross_ac", "cross_bd"))
        fields.extend([f"{total(group, m, 'cross_any')} / {total(group, m, 'cross_all')}",
                       total(group, m, "quads"), sum(int(g[m]["cross_any"]) > 0 for g in group),
                       sum(g[m]["fit_converged"] != "True" for g in group)])
        lines.append("| " + " | ".join(map(str, fields)) + " |")
    lines.extend(["", "| Stratum | Cases | Rim | Rim + CT | Midpoint + CT | Elastic + CT | Wins vs rim | Wins vs midpoint + CT | Review |",
                  "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
                  line(group, "All"), line(sub, "Both stages clear")])
    turns = sorted({(g["flow"]["scroll"], g["flow"]["turn"]) for g in group})
    for specimen in sorted({sc for sc, t in turns}):
        lines.append(line([g for g in group if g["flow"]["scroll"] == specimen], specimen))
    for kind in kinds:
        lines.append(line([g for g in group if g["flow"]["kind"] == kind], kind.title()))
    leave_out = []
    for sc, t in turns:
        def same(g):
            return (g["flow"]["scroll"], g["flow"]["turn"]) == (sc, t)
        lines.append(line([g for g in group if same(g)], f"{sc} w{int(t):03}"))
        rem = [g for g in group if not same(g)]
        leave_out.append(metric(rem, "flow") - metric(rem, "guided"))
    lines.extend(["", f"Leaving out one turn at a time, the mean change from adding CT ranges "
                  f"from {min(leave_out):+.2f} to {max(leave_out):+.2f} µm. This is a sensitivity check.", ""])
    for method in ("guided", "flow"):
        affected = sum(int(g[method]["over100"]) > 0 for g in sub)
        lines.append(f"- On the same {len(sub)} reviewable cases, **{METHODS[method]}**: "
                     f"normal {metric(sub, method):.3f} µm, XYZ {metric(sub, method, 'mean_xyz_um'):.3f} µm; "
                     f"{total(sub, method, 'over100')} sites above 100 µm across "
                     f"{affected} {'case' if affected == 1 else 'cases'}.")
    worst = max(sub, key=lambda g: float(g["flow"]["mean_normal_um"]))["flow"]
    lines += [f"- Highest mean among those CT proposals: `{worst['case']}`, "
              f"{float(worst['mean_normal_um']):.2f} µm; {worst['over100']} of {worst['n']} above 100 µm.",
              "", "Cases where CT increased the rim estimate's mean normal error:", ""]
    for g in group:
        a, b = g["guided"], g["flow"]
        delta = float(b["mean_normal_um"]) - float(a["mean_normal_um"])
        if delta > 0:
            lines.append(f"- `{b['case']}`: {delta:+.2f} µm ({'review' if b['eligible']=='True' else 'hold'}).")
    return lines + [""]


def report(path):
    data = cases(path)
    lines = ["# Four directions: paired results", "",
             "[Plan](../DIRECTIONS.md) · [Locations](windows.json) · [Scores](scores.csv) · "
             "[Method and limitations](../README.md) · [Rebuild](../direction_report.py)", "",
             "Every window is included. Each contributes its own mean absolute normal and Euclidean (XYZ) "
             "error in micrometres, with equal weight across windows. **>100** counts individual sites by "
             "normal error. **Flips** counts reversed triangle orientations against the released trace. "
             "**AC / BD** count proposed quads pierced by either guide when using a matching diagonal. "
             "**Any / all** count affected quads under at least one / every combination of diagonals. "
             "Unconverged refers to the starting geometry optimizer.", "",
             "The second table for each task gives normal errors. Wins count strictly lower error for "
             "**Rim + CT**. The review count uses the two original guide-based checks in the plan. "
             "The later same-chart veto on real missing regions is separate. Comparators are scored "
             "on the same cases without screening. The reviewable subset is selected using the rim "
             "method's results, so use the full set for method comparisons.", ""]
    lines.extend(section(data, "Open edges", KINDS[:4]))
    lines.extend(section(data, "Enclosed openings", KINDS[4:]))
    lines += [f"Source CSV SHA-256: `{sha256(path.read_bytes()).hexdigest()}`.", "",
              "Measured on Vesuvius Challenge data. Derived results: "
              "[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). "
              "[Attribution and changes](../../repair/DATA.md).", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scores", type=Path, default=DATA/"scores.csv")
    p.add_argument("--out", type=Path, help="Write a new Markdown file instead of checking the release")
    args = p.parse_args()
    text = report(args.scores)
    if args.out:
        with args.out.open("x", encoding="utf-8") as f:
            f.write(text)
    elif text != (DATA/"README.md").read_text(encoding="utf-8"):
        raise ValueError("Report changed")
    print("Checked 54 windows and 324 method rows.")
