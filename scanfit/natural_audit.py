"""Independently check the site census, refit the nominations and plot available CT."""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from natural import LocalCrop, assess_group
from natural_plate import collision_plate, render
from natural_search import Inputs, Window
from natural_target import crossing_pairs
from benchmark import write_csv
from ct import CHUNK, LEVEL
from download import digest, SCANS
from mesh import read, valid


def check(test, message):
    if not test:
        raise ValueError(message)


def table(study, name):
    with (study / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def audit_census(inputs, charts, directions, windows):
    """Use rectangular min/max filters instead of the search prefix sums."""
    actual = defaultdict(set)
    for row in windows:
        key = row["scroll"], int(row["turn"]), int(row["stride"]), row["direction"]
        actual[key].add((int(row["row"]), int(row["col"])))
    summary = {(r["scroll"], int(r["turn"]), int(r["stride"]), r["direction"]): r
               for r in directions}
    counted = 0
    for chart in charts:
        sc, turn = chart["scroll"], int(chart["turn"])
        v = valid(read(inputs.mesh[sc][turn])[0])
        labels, count = ndi.label(~v, structure=np.ones((3, 3)))
        boundary = np.unique(np.r_[labels[0], labels[-1], labels[:, 0], labels[:, -1]])
        external = np.isin(labels, boundary) & ~v
        enclosed = ~v & ~external
        components = count - int((boundary > 0).sum())
        check(v.sum() == int(chart["measured"]) and enclosed.sum() == int(chart["enclosed_sites"])
              and components == int(chart["enclosed_components"]), "Enclosed component mismatch")
        for s in dict.fromkeys((SCANS[sc]["stride"], 1)):
            for direction in ("down", "up", "left", "right"):
                key = sc, turn, s, direction
                side = direction in ("left", "right")
                reverse = direction in ("up", "left")
                raw = v.T if side else v
                ext = external.T if side else external
                if reverse:
                    raw, ext = raw[::-1], ext[::-1]
                a, b, width = 3*s+1, 8*s, 20*s+1
                nr, nc = len(raw)-a-b+1, raw.shape[1]-width+1
                cols = slice(width//2, width//2 + nc)
                anchors = ndi.minimum_filter(raw, size=(a, width))[a//2:a//2+nr, cols]
                outward = ndi.minimum_filter(ext, size=(b, width))[a+b//2:a+b//2+nr, cols]
                start = (len(raw)-1) % s if reverse else 0
                possible = anchors[start::s, ::s] & outward[start::s, ::s]
                row, col = np.nonzero(possible)
                row, col = row*s + start, col*s
                if reverse:
                    row = len(raw)-1-row
                expected = set(zip(col, row)) if side else set(zip(row, col))
                check(expected == actual[key] and len(expected) == int(summary[key]["exterior"])
                      and possible.size == int(summary[key]["placements"]), f"Site mismatch: {key}")
                counted += possible.size
    return counted


def summarize(windows, trials, directions):
    groups = sorted({(r["scroll"], r["stride"], "inside" if r["direction"] == "inside" else "panel")
                     for r in windows})
    for sc, stride, kind in groups:
        def here(x):
            return (x["scroll"] == sc and x["stride"] == stride
                    and (x["direction"] == "inside") == (kind == "inside"))

        all_rows = list(filter(here, windows))
        rows = list(filter(here, trials))
        covered = [r for r in rows if r["ct_status"] in ("proposed", "no signal")]
        yield dict(scroll=sc, stride=stride, task=kind,
                   placements=sum(int(r["placements"]) for r in directions if here(r)) if kind == "panel" else "",
                   runs=sum(int(r["runs"]) for r in directions if here(r)) if kind == "panel" else "",
                   candidates=len(all_rows), selected=len(rows),
                   anchors_cached=sum(r["anchors_cached"] == "True" for r in all_rows),
                   fit_failed=sum(r["ct_status"] == "fit failed" for r in rows),
                   geometry_pass=sum(r["geometry_pass"] == "True" for r in rows),
                   geometry_after_target=sum(r["geometry_after_target"] == "True" for r in rows),
                   outside_margin=sum(r["ct_status"] == "outside CT margin" for r in rows),
                   incomplete=sum(r["ct_status"] == "unavailable" for r in rows),
                   covered=len(covered), no_signal=sum(r["ct_status"] == "no signal" for r in covered),
                   original_hold_covered=sum(bool(r["original_hold"]) for r in covered),
                   local_hold_covered=sum(bool(r["local_hold"]) for r in covered),
                   new_hold=sum(bool(r["local_hold"]) and not r["original_hold"] for r in covered),
                   guide_ct_pass=sum(r["guide_ct_pass"] == "True" for r in covered),
                   target_cross_before=sum(int(r["original_target_cross_any"]) > 0 for r in covered),
                   target_cross_after=sum(int(r["local_target_cross_any"]) > 0 for r in covered),
                   ct_review=sum(r["ct_review"] == "True" for r in covered))


def proximity(inputs, trial):
    """Report near coincidences with vertices in *any* cached native chart."""
    sc = trial.window.scroll
    pitch = SCANS[sc]["pitch_um"]
    step = 1/inputs.scale[sc]
    for stage, surf in trial.surfaces.items():
        points = surf[trial.mask].astype(float)
        lo, hi = points.min(0)-2*step, points.max(0)+2*step
        dist = np.full(len(points), np.inf)
        nearest = None
        for turn, path in sorted(inputs.mesh[sc].items()):
            xyz, _ = read(path)
            near = np.ones(xyz.shape[:2], bool)
            for j in range(3):
                near &= (xyz[..., j] >= lo[j]) & (xyz[..., j] <= hi[j])
            rc = np.column_stack(np.nonzero(near))
            q = xyz[near]
            if len(q):
                ok = valid(q)
                d, ix = cKDTree(q[ok]).query(points, distance_upper_bound=2*step)
                if d.min() < dist.min():
                    r, c = rc[ok][ix[d.argmin()]]
                    nearest = dict(turn=turn, row=int(r), col=int(c))
                dist = np.minimum(dist, d)
        yield dict(case=trial.window.name, surface=stage, native_charts=len(inputs.mesh[sc]),
                   proposed_sites=len(points), radius_um=2*step*pitch,
                   min_distance_um=float(dist.min()*pitch) if np.isfinite(dist.min()) else None,
                   nearest=nearest, exact_matches=int((dist == 0).sum()),
                   within_half_native_step=int((dist < .5*step).sum()))


def audit(inputs, study, out):
    inventory = json.loads((study / "inventory.json").read_text())
    check(inputs.inventory == inventory["inputs"], "Mesh or CT lists changed")
    check(inventory["plan_sha256"] == digest(Path(__file__).with_name("NATURAL_PLAN.md")), "Plan changed")
    windows = table(study, "windows.csv")
    directions = table(study, "directions.csv")
    charts = table(study, "charts.csv")
    trials = table(study, "trials.csv")
    by_name = {r["case"]: r for r in trials}
    selected = {r["case"] for r in windows if r["selected"] == "True"}
    check(len(trials) == len(by_name) == inventory["selected"] and selected == set(by_name),
          "Incomplete or duplicate trial list")
    check(len(windows) == len({r["case"] for r in windows}) == inventory["total"],
          "Incomplete or duplicate location list")
    check({(r["scroll"], int(r["turn"])) for r in charts}
          == {(sc, t) for sc, d in inputs.inventory.items() for t in d["targets"]}, "Missing chart")
    for r in windows:
        check(r["anchors_cached"] != "True" or r["selected"] == "True", "Skipped covered anchors")
    for r in trials:
        offered = (r["ct_status"] == "proposed" and not r["original_hold"] and not r["local_hold"]
                   and float(r["actual_max_voxels"]) > 0)
        check((r["guide_ct_pass"] == "True") == offered, "Incorrect guide-stage decision")
        check((r["ct_review"] == "True") == (offered and not r["target_hold"]),
              "Incorrect final decision")
        if offered:
            check(r["original_cross_any"] == r["local_cross_any"] == "0", "Review with a crossing")
            check(bool(r["target_hold"]) == (int(r["original_target_cross_any"]) > 0 or
                                              int(r["local_target_cross_any"]) > 0),
                  "Missing same-chart hold")
    count = audit_census(inputs, charts, directions, windows)
    print("Confirmed", count, "oriented placements", flush=True)
    write_csv(out / "summary.csv", list(summarize(windows, trials, directions)))
    examples = json.loads((study / "requests.json").read_text())
    observations, witnesses, plates = [], [], []
    refits = 0
    for e in examples:
        sc, t, stride = e["scroll"], e["turn"], e["stride"]
        w = Window(sc, t, stride, e["direction"], e["native_row"], e["native_col"],
                   e["height"], e["width"], e["sites"])
        row = by_name[w.name]
        w.anchors_cached = row["anchors_cached"] == "True"
        trial, = assess_group(inputs, sc, t, stride, [w])
        refits += 1
        for key in ("ct_status", "original_hold", "local_hold", "geometry_pass", "guide_ct_pass",
                    "original_target_cross_any", "local_target_cross_any", "target_hold", "ct_review"):
            check(str(trial.record.get(key, "")) == row[key], f"{w.name}: {key} changed")
        prefix = SCANS[sc]["ct"] + f"{LEVEL[sc]}/"
        keys = {prefix + "/".join(map(str, k)) for k in trial.chunks}
        missing = {prefix + "/".join(map(str, k)) for k in trial.chunks.difference(inputs.ct[sc])}
        check(keys == set(e["cached_keys"] + e["missing_keys"]) and missing == set(e["missing_keys"])
              and len(missing)*CHUNK**3 == e["missing_bytes"], "Unreproducible budget")
        observations.extend(proximity(inputs, trial))
        if trial.record["guide_ct_pass"]:
            crop = LocalCrop(inputs, sc, trial.chunks)
            render(trial, crop, out / (w.name + ".png"))
            if trial.record["target_hold"]:
                raw = read(inputs.mesh[sc][t])[0]
                pairs = list(crossing_pairs(trial, raw))
                witnesses.extend(pairs)
                plates.append(collision_plate(trial, raw, pairs, inputs, LocalCrop,
                                              out / (w.name + "_crossings.png")))
    nominated = {e["case"] for e in examples}
    for r in windows:
        name = r["case"]
        if name in nominated or by_name.get(name, {}).get("guide_ct_pass") != "True":
            continue
        sc, turn, stride = r["scroll"], int(r["turn"]), int(r["stride"])
        w = Window(sc, turn, stride, r["direction"], int(r["row"]), int(r["col"]),
                   int(r["height"]), int(r["width"]), int(r["sites"]), anchors_cached=True)
        trial, = assess_group(inputs, sc, turn, stride, [w])
        refits += 1
        check(trial.record["guide_ct_pass"] and trial.record["target_hold"] == by_name[name]["target_hold"],
              "Second CT check changed")
        observations.extend(proximity(inputs, trial))
        witnesses.extend(crossing_pairs(trial, read(inputs.mesh[sc][turn])[0]))
    if witnesses:
        write_csv(out / "witnesses.csv", witnesses)
    report = dict(placements=count, selected=len(trials), refitted=refits,
                  proximity=observations, collision_plates=plates)
    (out / "checks.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "followup", "study", "out"):
        p.add_argument("--"+key, type=Path, required=True)
    args = p.parse_args()
    if any(p.resolve() in args.out.resolve().parents for p in (args.original, args.followup, args.study)):
        p.error("Output must be outside the input directories")
    args.out.mkdir(parents=True, exist_ok=False)
    audit(Inputs(args.original, args.followup), args.study, args.out)
