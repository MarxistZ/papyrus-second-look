"""Check the local tables and draw a descriptive chart from measured rows.

SPDX-License-Identifier: MIT
Copyright (c) 2026 Papyrus Second Look contributors.
Data: Vesuvius Challenge, CC BY-NC 4.0. See README.md.
"""
import argparse
import csv
from html import escape
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent


def table(file):
    data = {}
    with file.open(newline="") as fh:
        for row in csv.DictReader(fh):
            case = data.setdefault(row["case"], {})
            if row["method"] in case:
                raise ValueError(f"Duplicate {row['case']} {row['method']}")
            case[row["method"]] = row
    return data


def chart(panels):
    credit = ("Data: Vesuvius Challenge, CT Scans of Herculaneum Papyri · CC BY-NC 4.0. "
              "Released chart positions masked, estimated and scored. Full credit in README.md.")
    head = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Withheld chart positions · independent controls</title>
<style>
body{margin:0;font:14px/1.38 var(--font-sans,system-ui);color:var(--foreground,#202e36)}
h2{font-size:16px;margin:0}h3{font-size:14px;margin:16px 0 4px}
small{font-size:12px}figure{margin:0}
.row{display:grid;grid-template-columns:minmax(138px,34%) 1fr 52px;align-items:center;gap:6px;
font-size:12px;margin:4px 0}.row b{text-align:right;font-variant-numeric:tabular-nums}
svg{width:100%;height:12px}figcaption{margin-top:14px;font-size:12px}
</style><body><figure><h2>Mean absolute error along the withheld normal (µm)</h2>
<small>One vote per case. Lower is better. Each panel has its own zero-based scale.</small>"""
    pieces = [head]
    for title, records in panels:
        pieces.append(f"<h3>{escape(title)}</h3>")
        extent = max(v for _, v, _ in records)
        for name, val, accent in records:
            color = "#088878" if accent else "#7186a1"
            pieces.append(
                f'<div class="row"><span>{escape(name)}</span>'
                f'<svg aria-hidden="true" viewBox="0 0 100 10" preserveAspectRatio="none">'
                f'<rect width="{100 * val / extent:.5f}" height="10" fill="{color}"/></svg>'
                f'<b>{val:.2f}</b></div>')
    pieces.append('<figcaption>Midpoint + CT and Rim + CT share the same valid ray indices; 18 rays were '
                  'excluded across two edge cases. SSD uses all original rim rays. TPS and the curvature '
                  'start are independent geometry formulas. '
                  'No native VC3D or full Scrollphase run.<br>' + escape(credit) +
                  '</figcaption></figure></body></html>')
    return "\n".join(pieces) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repair", type=Path, required=True)
    parser.add_argument("--scanfit", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--measurements", type=Path, default=ROOT)
    args = parser.parse_args()
    original = table(args.repair / "results" / "holdout.csv")
    half = table(args.repair / "results" / "blend.csv")
    fresh = table(args.scanfit / "fresh.csv")
    geo = table(args.measurements / "geometry.csv")
    ct = table(args.measurements / "ct.csv")
    common = table(args.measurements / "common.csv")
    if not (len(original) == 900 and len(half) == 540 and len(fresh) == 42
            and geo.keys() == original.keys() | fresh.keys()
            and ct.keys() == common.keys() == fresh.keys()):
        raise ValueError("Incompatible cohorts")
    for case in fresh:
        if abs(float(fresh[case]["flow"]["mean_normal_um"]) -
               float(ct[case]["flow"]["mean_normal_um"])) > 1e-4:
            raise ValueError("Flow replay differs")
        for method in ("flow", "mid_flow"):
            a = ct[case][method]
            b = common[case][method]
            if int(b["excluded_rays"]) == 0 and a["mean_normal_um"] != b["mean_normal_um"]:
                raise ValueError("Comparison outside exclusion region changed")

    panels = []
    for group, kinds, n in (("Large openings", ("square", "strip", "oblique"), 540),
                            ("Small openings", ("small",), 180),
                            ("One-sided panels", ("panel",), 180),
                            ("Follow-up openings", ("interior",), 14),
                            ("Follow-up edges", ("top", "bottom"), 28)):
        pool = fresh if group.startswith("Follow") else original
        ids = [i for i in pool if pool[i]["guided"]["kind"] in kinds]
        if len(ids) != n:
            raise ValueError("Incomplete group")
        columns = [(pool, "guided", "Rim correction")]
        if kinds[0] in ("square", "small", "interior"):
            columns[:0] = [(geo, "mask_tps", "Masked TPS"), (geo, "curvature_start", "Curvature start")]
        else:
            columns.insert(0, (geo, "straight_off", "Straight, CT off"))
        if kinds[0] == "square":
            columns.insert(-1, (half, "half", "50:50 blend"))
        if pool is fresh:
            columns.extend([(ct, "discrete_ssd", "Rim + CT (SSD)"),
                            (common, "mid_flow", "Midpoint + CT"),
                            (common, "flow", "Rim + CT")])
        values = []
        for src, name, label in columns:
            rows = [src[i][name] for i in ids]
            for r, i in zip(rows, ids):
                for col in ("n", "row", "col", "stride", "kind", "scroll", "turn"):
                    if r[col] != pool[i]["guided"][col]:
                        raise ValueError(f"Unmatched {i}: {col}")
            avg = mean(float(r["mean_normal_um"]) for r in rows)
            print(group, name, len(rows), "normal", round(avg, 4),
                  "xyz", round(mean(float(r["mean_xyz_um"]) for r in rows), 4),
                  ">100", sum(int(r["over100"]) for r in rows))
            if name != "straight_off":
                values.append((label, avg, name == ("flow" if pool is fresh else "guided")))
        if kinds[0] != "panel":
            panels.append((f"{group} · {n} cases", values))
    if args.out:
        with args.out.open("x") as f:
            f.write(chart(panels))


if __name__ == "__main__":
    main()
