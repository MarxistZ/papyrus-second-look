# SPDX-License-Identifier: MIT
"""Replay the 34 preselected natural openings. No chart output; see REAL_EXTRA.md."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from hashlib import sha256
from importlib.metadata import version
from itertools import combinations, groupby
import json
from pathlib import Path
import platform

import numpy as np
from PIL import Image

import natural
from natural_search import Window
from natural_target import crossing_pairs
from real_extra_data import DATA, HERE, charts, check, scan
from real_extra_guide import crossing_view, witnesses as guide_witnesses
from real_extra_plate import CREDIT, LICENCE, PLANNED, SOURCE, draw
from benchmark import write_csv
from ct import LEVEL, needed
from download import SCANS, digest
from mesh import read, valid

SURVEY = Path(natural.__file__).resolve().parent / "natural-results"
REQUEST_SHA = "dad9bec963ac8dfd8a742a2f14c5a59b528ced2b92fefc93e56647cb142e213e"
SCAN_SHA = "0d2ee17180ddb04203201336a36788b2af6d831a4ef42660078a856aa6eb704c"


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def cohort(request):
    """Cross-check the frozen schedule against every qualifying original row."""
    for name, expected in request["source_sha256"].items():
        check(digest(SURVEY / name) == expected, "Changed survey: " + name)
    saved = request["cases"]
    selected = {}
    for tag, filename in (("study", "study/trials.csv"), ("supplement", "supplement/overlaps.csv")):
        for r in rows(SURVEY / filename):
            if r["geometry_after_target"] == "True":
                name = r["case"]
                check(name not in selected and saved[name]["cohort"] == tag
                      and r["ct_status"] == "unavailable" and r["geometry_pass"] == "True"
                      and not r["original_hold"] and not r["target_hold"]
                      and len(saved[name]["zyx"]) == int(r["chunks"]), "Survey mismatch: " + name)
                selected[name] = r
    windows = []
    for r in rows(SURVEY / "study/windows.csv"):
        name = r["case"]
        if name not in selected:
            continue
        previous = selected[name]
        w = Window(r["scroll"], int(r["turn"]), int(r["stride"]), r["direction"],
                   int(r["row"]), int(r["col"]), int(r["height"]), int(r["width"]),
                   int(r["sites"]), run=int(r["run"]))
        check(w.name == name and w.stride == 1 and not r["issue"]
              and (r["selected"] == "True") == (saved[name]["cohort"] == "study")
              and all(previous[k] == r[k] for k in ("scroll", "turn", "row", "col", "sites",
                                                     "stride", "direction")), "Window changed: " + name)
        windows.append(w)
    check(len(windows) == 34 and selected.keys() == saved.keys() == {w.name for w in windows},
          "Missing or repeated placement")
    return windows


def native_sites(trial):
    """Return the actual native missing indices in NumPy row-major mask order."""
    w = trial.window
    i, j = np.nonzero(trial.mask)
    if w.direction in ("up", "left"):
        i = -i
    if w.direction in ("right", "left"):
        i, j = j, i
    return [(w.scroll, w.turn, int(r), int(c)) for r, c in zip(w.row+i, w.col+j, strict=True)]


def verify(trial, raw, nfaces, saved):
    w, row = trial.window, trial.record
    src, mask = w.checked(raw)
    check(np.array_equal(trial.mask, mask) and
          all(np.all(raw[r, c] == -1) for _, _, r, c in native_sites(trial)),
          "Observed coordinate used as a missing site")
    check(saved["zyx"] == ["/".join(map(str, k)) for k in sorted(trial.chunks)],
          "Geometry requested a different CT footprint: " + w.name)
    check(set(trial.surfaces) == {"original", "local"} and row["missing_chunks"] == 0
          and row["ct_status"] in ("proposed", "no signal"), "Incomplete fit: " + w.name)
    check(row["target_quads"] == nfaces and nfaces > 0, "Incomplete target: " + w.name)
    for stage, x in trial.surfaces.items():
        check(np.array_equal(x[~mask].view("u4"), src[~mask].view("u4")),
              "Changed measured vertex: " + w.name)
        check(row[stage+"_quads"] > 0 and (not row[stage+"_cross_any"] or row[stage+"_hold"]),
              "Unchecked guide crossing")
    guide = (row["ct_status"] == "proposed" and row["actual_max_voxels"] > 0
             and not row["original_hold"] and not row["local_hold"])
    target = bool(row["original_target_cross_any"] or row["local_target_cross_any"])
    check(row["guide_ct_pass"] == guide and bool(row["target_hold"]) == target
          and row["ct_review"] == (guide and not target), "Review rule mismatch: " + w.name)
    reason = (row["ct_status"] if row["ct_status"] != "proposed"
              else "zero movement" if not row["actual_max_voxels"] else "")
    reasons = (row["original_hold"], reason, row["local_hold"], row["target_hold"])
    row.update(cohort=saved["cohort"], run=w.run if w.panel else "", level=LEVEL[w.scroll],
               decision="REVIEW ONLY" if row["ct_review"] else "HOLD",
               hold_reason="; ".join(filter(None, reasons)))


def evaluate(inputs, windows, request):
    trials, witnesses = [], []

    def key(w):
        return w.scroll, w.turn

    for (sc, turn), group in groupby(sorted(windows, key=key), key):
        group = list(group)
        raw = read(inputs.mesh[sc][turn])[0]
        v = valid(raw)
        nfaces = int((v[1:, 1:] & v[1:, :-1] & v[:-1, 1:] & v[:-1, :-1]).sum())
        del v
        for w in group:
            src, mask = w.checked(raw)
            w.anchors_cached = needed([src[~mask] / 2**LEVEL[sc]]).issubset(inputs.ct[sc])
        batch = natural.assess_group(inputs, sc, turn, 1, group)
        for trial in batch:
            verify(trial, raw, nfaces, request["cases"][trial.window.name])
            trial.record["sparse_blocks"] = len(trial.chunks & inputs.sparse[sc])
            # Repeat the full target check by bounding boxes, without the tree.
            witnesses.extend(crossing_pairs(trial, raw))
        trials.extend(batch)
        del raw
    check(len(trials) == len(windows) and {t.window.name for t in trials} == request["cases"].keys(),
          "Incomplete cohort")
    return trials, witnesses


def overlaps(trials):
    """Compare separately fitted crops at identical UV indices, including holds."""
    maps = {t.window.name: {key: i for i, key in enumerate(native_sites(t))}
            for t in trials if t.window.panel}
    for a, b in combinations([t for t in trials if t.window.panel], 2):
        ma, mb = maps[a.window.name], maps[b.window.name]
        common = sorted(ma.keys() & mb.keys())
        if not common:
            continue
        r = dict(first=a.window.name, second=b.window.name, shared_sites=len(common),
                 supplement="supplement" in (a.record["cohort"], b.record["cohort"]),
                 both_review=a.record["ct_review"] and b.record["ct_review"])
        for stage in ("original", "local"):
            x = a.surfaces[stage][a.mask][[ma[k] for k in common]].astype(float)
            y = b.surfaces[stage][b.mask][[mb[k] for k in common]].astype(float)
            d = np.linalg.norm(x-y, axis=1)*SCANS[a.window.scroll]["pitch_um"]
            _, _, i, j = common[d.argmax()]
            r.update({stage+"_mean_um": float(d.mean()), stage+"_max_um": float(d.max()),
                      stage+"_max_row": i, stage+"_max_col": j})
        yield r


def summarize(trials):
    def key(t):
        return t.record["cohort"], t.window.scroll, "edge" if t.window.panel else "enclosed"

    for (tag, sc, task), group in groupby(sorted(trials, key=key), key):
        group = list(group)
        records = [t.record for t in group]
        sites = Counter(s for t in group for s in native_sites(t))
        runs = {(t.window.turn, t.window.direction, t.window.run) for t in group if t.window.panel}
        yield dict(cohort=tag, scroll=sc, task=task, cases=len(group), runs=len(runs) if runs else "",
                   positions=sum(sites.values()), distinct_indices=len(sites),
                   complete=sum(r["missing_chunks"] == 0 for r in records),
                   base_hold=sum(not r["geometry_after_target"] for r in records),
                   no_signal=sum(r["ct_status"] == "no signal" for r in records),
                   zero_motion=sum(r["actual_max_voxels"] == 0 for r in records),
                   local_hold=sum(bool(r["local_hold"]) for r in records),
                   guide_hit_before=sum(r["original_cross_any"] > 0 for r in records),
                   guide_hit_after=sum(r["local_cross_any"] > 0 for r in records),
                   target_hit_before=sum(r["original_target_cross_any"] > 0 for r in records),
                   target_hit_after=sum(r["local_target_cross_any"] > 0 for r in records),
                   held=sum(not r["ct_review"] for r in records),
                   review_only=sum(r["ct_review"] for r in records))


def results(inputs, trials, witnesses, out):
    out.mkdir(parents=True, exist_ok=False)
    tables = {"trials.csv": [t.record for t in trials], "summary.csv": list(summarize(trials)),
              "overlaps.csv": list(overlaps(trials))}
    if witnesses:
        tables["witnesses.csv"] = witnesses
    pairs = list(guide_witnesses(inputs, trials))
    if pairs:
        tables["guide-pairs.csv"] = pairs
    for name, records in tables.items():
        write_csv(out / name, records)
    images = draw(inputs, trials, out)
    if pairs:
        case, = {p["case"] for p in pairs}
        hit = next(t for t in trials if t.window.name == case)
        images["guide-crossing.png"] = crossing_view(inputs, hit, pairs, out / "guide-crossing.png")
    record = dict(requests_sha256=REQUEST_SHA, scan_sha256=SCAN_SHA,
                  versions={"python": platform.python_version(),
                            **{s: version(s) for s in ("numpy", "scipy", "tifffile", "Pillow")}},
                  charts=sum(map(len, inputs.mesh.values())), ct_blocks=sum(map(len, inputs.ct.values())),
                  sparse_blocks=sum(map(len, inputs.sparse.values())),
                  cases=len(trials), target_rechecks=sum(len(t.surfaces) for t in trials),
                  target_intersection_pairs=len(witnesses), guide_intersection_pairs=len(pairs),
                  data_credit=SOURCE + " " + LICENCE,
                  tables={n: digest(out / n) for n in tables}, images=images)
    with (out / "record.json").open("x") as f:
        json.dump(record, f, indent=2, allow_nan=False)
        f.write("\n")


def verify_results(folder, request):
    """Check a release offline, without meshes or scan data."""
    record = json.loads((folder / "record.json").read_text())
    check(record["requests_sha256"] == REQUEST_SHA
          and record["scan_sha256"] == digest(DATA / "scan-sha256.json")
          and record["ct_blocks"] == request["distinct_blocks"], "Different input manifest")
    tables = {"trials.csv", "overlaps.csv", "summary.csv"}
    if record["target_intersection_pairs"]:
        tables.add("witnesses.csv")
    if record["guide_intersection_pairs"]:
        tables.add("guide-pairs.csv")
    check(tables == record["tables"].keys()
          and all(digest(folder / n) == record["tables"][n] for n in tables), "Changed table")
    records = rows(folder / "trials.csv")
    by_name = {r["case"]: r for r in records}
    check(len(records) == record["cases"] == len(by_name) == 34
          and by_name.keys() == request["cases"].keys(), "Different case set")
    for r in records:
        guide = (r["ct_status"] == "proposed" and float(r["actual_max_voxels"]) > 0
                 and not r["original_hold"] and not r["local_hold"])
        target = int(r["original_target_cross_any"]) + int(r["local_target_cross_any"])
        ok = guide and not target
        check(r["cohort"] == request["cases"][r["case"]]["cohort"]
              and r["missing_chunks"] == "0" and int(r["target_quads"]) > 0
              and r["ct_status"] == ("proposed" if int(r["gradient_edges"]) >= .3*int(r["edges"])
                                     else "no signal")
              and r["guide_ct_pass"] == str(guide) and bool(r["target_hold"]) == bool(target)
              and r["ct_review"] == str(ok) and r["decision"] == ("REVIEW ONLY" if ok else "HOLD")
              and (not ok or r["original_cross_any"] == r["local_cross_any"] == "0"),
              "Inconsistent decision: " + r["case"])
    if "guide-pairs.csv" in tables:
        pairs = rows(folder / "guide-pairs.csv")
        check(len(pairs) == record["guide_intersection_pairs"], "Incorrect witness count")
        for r in records:
            for stage in ("original", "local"):
                cells = {(p["local_row"], p["local_col"]) for p in pairs
                         if p["case"] == r["case"] and p["stage"] == stage}
                check(len(cells) == int(r[stage+"_cross_any"]), "Guide witnesses disagree")
    images = record["images"]
    check({n.name for n in folder.glob("*.png")} == images.keys(), "Changed set of figures")
    for name, item in images.items():
        path = folder / name
        check(item["decision"] == by_name[item["case"]]["decision"]
              and item["sha256"] == digest(path), "Changed figure: " + name)
        with Image.open(path) as image:
            check(image.format == "PNG" and image.info.get("Source") == SOURCE
                  and image.info.get("License") == LICENCE and image.info.get("Data authors") == CREDIT
                  and sha256(image.convert("RGB").tobytes()).hexdigest() == item["rgb_sha256"],
                  "Changed pixels or credit: " + name)
    check({n+".png" for n in PLANNED.values()} | {"guide-crossing.png", "hold.png"} == images.keys()
          and all(images[n+".png"]["case"] == case for case, n in PLANNED.items()),
          "Planned illustrations changed")
    print(f"Checked {len(records)} placements, {len(images)} figures and {len(tables)} tables.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original", type=Path, help="Existing repair cache (read-only)")
    p.add_argument("--followup", type=Path, help="Existing scanfit cache (read-only)")
    p.add_argument("--extra", type=Path, help="Separate partial CT cache for this study")
    p.add_argument("--fetch", action="store_true", help="Populate missing, pinned CT files in --extra")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path, help="Replay into a new directory outside the caches")
    mode.add_argument("--check", nargs="?", const=DATA, type=Path,
                      help="Check tables and figures only (default: published directory)")
    args = p.parse_args()
    check(digest(DATA / "requests.json") == REQUEST_SHA
          and digest(DATA / "scan-sha256.json") == SCAN_SHA, "Changed acquisition or digest manifest")
    request = json.loads((DATA / "requests.json").read_text())
    pins = json.loads((DATA / "scan-sha256.json").read_text())
    check(pins["requests_sha256"] == REQUEST_SHA
          and digest(HERE / "REAL_EXTRA_PLAN.md") == request["plan_sha256"], "Changed plan")
    windows = cohort(request)
    paths = (args.original, args.followup, args.extra)
    if args.check:
        if any(paths) or args.fetch:
            p.error("--check is offline and takes no cache arguments")
        verify_results(args.check, request)
        return
    if not all(paths) or args.out.exists() or args.out.is_symlink() or args.extra.is_symlink():
        p.error("Supply all three caches and a new output directory; avoid symlinks")
    resolved = [q.resolve() for q in (*paths, args.out)]
    if any(a == b or a in b.parents or b in a.parents for a, b in combinations(resolved, 2)):
        p.error("Keep all three caches and the output separate")
    original, followup, extra, out = resolved
    inputs = charts(windows, original, followup)
    scan(inputs, original, extra, request, pins, args.fetch)
    trials, witnesses = evaluate(inputs, windows, request)
    results(inputs, trials, witnesses, out)
    verify_results(out, request)


if __name__ == "__main__":
    main()
