"""Read-only audit of the two designs, source hashes, tables and sampling frames.

SPDX-License-Identifier: MIT
For the separate CC BY-NC 4.0 data terms and attribution see README.md.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean, median

import numpy as np
import tifffile


PITCH = {"PHerc0139": 9.362, "PHerc0172": 7.910, "PHerc1667": 2.399}
NEW = {"PHerc0139": [29, 39, 51], "PHerc0172": [59, 71, 83], "PHerc1667": [12]}
OLD = {"PHerc0139": [26, 32, 42, 55], "PHerc0172": [56, 68, 80, 92],
       "PHerc1667": [29, 32, 35, 38]}
METHODS = ("elastic", "mid_elastic", "half", "guided", "flow")
SHAPES = {"square": (31, 31), "strip": (19, 39), "oblique": (33, 33),
          "panel": (14, 25), "small": (15, 15)}
LARGE = ("square", "strip", "oblique")


def args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repair", type=Path, default=Path("repair"))
    p.add_argument("--study", type=Path, default=Path("scanfit"))
    p.add_argument("--old-cache", type=Path, default=Path("cache"))
    p.add_argument("--cache", type=Path, default=Path("scanfit-cache"))
    return p.parse_args()


def check(ok, *why):
    if not ok:
        raise ValueError(why)


def read(path):
    return json.loads(path.read_text())


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def index(records, fields=("case", "method")):
    out = {tuple(r[k] for k in fields): r for r in records}
    check(len(out) == len(records), "duplicate key", fields)
    return out


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def stride(sc):
    return 3 if sc == "PHerc1667" else 1


def level(sc):
    return 2 if sc == "PHerc1667" else 0


def mesh(cache, sc, turn, native=False):
    folder = cache / sc / f"w{turn:03}.tifxyz"
    s = 1 if native else stride(sc)
    scale = read(folder / "meta.json")["scale"]
    check(scale[0] == scale[1] and abs(scale[0] - .05) < 1e-8, sc, turn, scale)
    planes = [tifffile.imread(folder / f"{c}.tif", maxworkers=1)[::s, ::s].copy() for c in "xyz"]
    xyz = np.stack(planes, -1)
    check(xyz.dtype == np.float32 and np.isfinite(xyz).all() and
          np.all(((xyz >= 0).all(-1) & (xyz[..., 2] > 0)) | (xyz == -1).all(-1)), sc, turn)
    return xyz, s / scale[0]


def verify_files(a):
    old, new = read(a.repair / "scans.json"), read(a.study / "triplets.json")
    for row in (a.repair / "protocol.sha256").read_text().splitlines():
        digest, file = row.split()
        check(sha(a.repair / file) == digest, "protocol digest", file)
    legacy = read(a.repair / "sha256.json")
    fresh = read(a.study / "mesh-sha256.json") | read(a.study / "scan-sha256.json")
    chunks = read(a.study / "chunks.json")
    for sc, cfg in old.items():
        check(cfg["pitch_um"] == PITCH[sc] and cfg["stride"] == stride(sc), sc)
        check(cfg["volume"] == new[sc]["volume"] and cfg["test"] == OLD[sc] and
              new[sc]["targets"] == NEW[sc], sc, "turns or volume")
        sequences = [t + d for t in cfg["dev"] + OLD[sc] + NEW[sc] for d in (-1, 0, 1)]
        check(len(set(sequences)) == len(sequences), "reused turn", sc)
        check(set(cfg["meshes"]) == {str(t+d) for t in cfg["dev"]+OLD[sc] for d in (-1, 0, 1)}, sc)
        check(set(new[sc]["meshes"]) == {str(t+d) for t in NEW[sc] for d in (-1, 0, 1)}, sc)
    zero = hashlib.sha256(bytes(128**3)).hexdigest()
    for spec, manifest, cache in ((old, legacy, a.old_cache), (new, fresh, a.cache)):
        mapping = {}
        for sc, cfg in spec.items():
            for t, prefix in cfg["meshes"].items():
                check(f"w{int(t):03}_" in prefix and cfg["volume"] in prefix and
                      prefix.endswith(f"-{PITCH[sc]}um.tifxyz/"), sc, prefix)
                for file in ("x.tif", "y.tif", "z.tif", "meta.json"):
                    mapping[prefix + file] = cache / sc / f"w{int(t):03}.tifxyz" / file
            base = old[sc]["ct"] + str(level(sc)) + "/"
            keys = {k for k in manifest if k.startswith(base)}
            if spec is new:
                check(keys == {base + "/".join(map(str, loc)) for loc in chunks[sc]}
                      and len(keys) == len(chunks[sc]), sc, "scan plan")
            for key in keys:
                tail = key[len(base):].split("/")
                check(len(tail) == 3 and all(t.isdigit() for t in tail), key)
                mapping[key] = cache / "ct" / sc / str(level(sc)) / "/".join(tail)
                check(mapping[key].stat().st_size == 128**3, key)
        check(mapping.keys() == manifest.keys(), "manifest coverage")
        for k, path in mapping.items():
            check(sha(path) == manifest[k], "cache digest", k)
        print("fresh" if spec is new else "old", "verified files", len(mapping),
              "bytes", sum(f.stat().st_size for f in mapping.values()),
              "all-zero chunks", sum(v == zero for v in manifest.values()))
    overlap = fresh.keys() & legacy.keys()
    check(all("/volumes/" in k and fresh[k] == legacy[k] for k in overlap), "input reuse")
    check(not (set(read(a.study / "mesh-sha256.json").values()) & set(legacy.values())), "mesh bytes")
    print("Shared CT keys with identical bytes", dict(Counter(k.split("/")[0] for k in overlap)))
    print("fresh.csv SHA-256", sha(a.study / "fresh.csv"))


def shuffled(available, shape, rng):
    """Use summed-area tables, without erosion or the production selector."""
    h, w = shape
    sat = np.pad(~available, ((1, 0), (1, 0))).cumsum(0, dtype="i4").cumsum(1, dtype="i4")
    empty = (sat[h:, w:] + sat[:-h, :-w]) == (sat[h:, :-w] + sat[:-h, w:])
    choices = np.flatnonzero(empty)
    width = empty.shape[1]
    return (divmod(int(x), width) for x in rng.permutation(choices))


def draw(available, sc, t, count, fresh):
    seed = (30261229 + 1000*int(sc[5:]) if fresh else 20261229 + 100*int(sc[5:])) + t
    rng = np.random.default_rng(seed)
    shapes = {"interior": (21, 21)} if fresh else SHAPES
    draws = {k: shuffled(available, shape, rng) for k, shape in shapes.items()}
    occupied = np.zeros_like(available)
    for i in range(count):
        kind = list(shapes)[i % len(shapes)]
        h, w = shapes[kind]
        for y, x in draws[kind]:
            rect = np.s_[y:y+h, x:x+w]
            if not occupied[rect].any():
                check(available[rect].all(), sc, t, y, x)
                occupied[rect] = True
                yield i, kind, y, x, h, w
                break
        else:
            raise ValueError((sc, t, "insufficient windows"))


def fresh_cases(target, sc, t):
    for i, _, y, x, _, _ in draw(target[..., 2] > 0, sc, t, 2, True):
        for kind, start, stop in (("interior", 0, 21), ("top", 0, 12), ("bottom", 9, 21)):
            patch = target[y+start:y+stop, x:x+21]
            if kind == "top":
                patch = patch[::-1]
            hole = np.zeros(patch.shape[:2], bool)
            if kind == "interior":
                hole[4:17, 4:17] = True
            else:
                hole[4:] = True
            yield f"{sc}_w{t:03}_{i:03}_{kind}", y+start, x, patch.copy(), hole


def validate_windows(a, data):
    places = {(d["case"], d["row"], d["col"], d["stride"]) for d in read(a.study / "windows.json")}
    expected = set()
    for sc, ts in NEW.items():
        for t in ts:
            target, _ = mesh(a.cache, sc, t)
            for name, y, x, _, hole in fresh_cases(target, sc, t):
                expected.add((name, y, x, stride(sc)))
                for m in METHODS:
                    r = data[name, m]
                    check((r["scroll"], int(r["turn"]), r["kind"], int(r["row"]), int(r["col"]),
                           int(r["stride"]), int(r["n"])) ==
                          (sc, t, name.split("_")[-1], y, x, stride(sc), hole.sum()), name, m)
    check(len(data) == 210 and len(expected) == 42 and expected == places, "fresh locations")
    root = a.repair / "results"
    native = index(rows(root / "native.csv"))
    dims = dict(square=529, strip=341, oblique=497, panel=250, small=49)
    for phase, count in (("dev", 60), ("holdout", 75)):
        results = index(rows(root / (phase + ".csv")))
        for sc, turns in OLD.items():
            for t in (turns if phase == "holdout" else ([36, 48] if sc == "PHerc0139" else [])):
                s = stride(sc)
                chart, _ = mesh(a.old_cache, sc, t, native=True)
                free = chart[..., 2] > 0
                for i, kind, y, x, h, w in draw(free[::s, ::s].copy(), sc, t, count, False):
                    name = f"{sc}_w{t:03}_{i:03}_{kind}"
                    r = results[name, "guided"]
                    check([int(r[k]) for k in ("row", "col", "stride", "n")] ==
                          [y, x, s, dims[kind]], name)
                    if s == 3:
                        free[max(0, y*3-3):(y+h)*3+3, max(0, x*3-3):(x+w)*3+3] = False
                if s == 3:
                    for i in range(25):
                        r = native[f"{sc}_w{t:03}_{i:03}_native39", "guided"]
                        y, x = int(r["row"]), int(r["col"])
                        patch = free[y:y+47, x:x+47]
                        check(patch.size == 47**2 and patch.all(), "native overlap", t, i)
                        patch[:] = False
        print(phase, "random frame locations matched", sum(m == "guided" for _, m in results))
    print("Native stress test: 100 disjoint footprints; fresh: 14 frames, 42 masks, 210 scores")


def mean(group, field="mean_normal_um"):
    return fmean(float(r[field]) for r in group)


def legacy_scores(a):
    root = a.repair / "results"
    hold = index(rows(root / "holdout.csv"))
    cross = index(rows(root / "crossings.csv"))
    blend = index(rows(root / "blend.csv"))
    primary = [c for (c, m), r in hold.items() if m == "guided" and r["kind"] in LARGE]
    check(len(hold) == 6840 and len(cross) == 5400 and len(blend) == 1080 and len(primary) == 540,
          "old table cardinality")
    for (c, m), r in cross.items():
        if m == "guided":
            check(r["initial_hold"] == hold[c, m]["hold"] and
                  r["offer"] == str(not r["initial_hold"] and int(r["cross_any"]) == 0), c)
    guided = [hold[c, "guided"] for c in primary]
    allowed = [r for r in guided if cross[r["case"], "guided"]["offer"] == "True"]
    print("Old primary: n vertices, cm2, initial passes, final passes, passes with >100",
          sum(int(r["n"]) for r in guided), round(sum(float(cross[c, "guided"]["masked_area_cm2"])
          for c in primary), 3), sum(not r["hold"] for r in guided), len(allowed),
          sum(int(r["over100"]) > 0 for r in allowed))
    for m in ("hermite", "plate", "vc", "elastic", "midpoint", "offset",
              "mid_elastic", "half", "blend", "guided"):
        table = blend if m in ("half", "blend") else hold
        group = [table[c, m] for c in primary]
        print("old", m, f"N {mean(group):.4f} XYZ {mean(group, 'mean_xyz_um'):.4f}",
              ">100", sum(int(r["over100"]) for r in group),
              "guided wins", sum(float(b["mean_normal_um"]) < float(x["mean_normal_um"])
                                 for b, x in zip(guided, group)))
    native = rows(root / "native.csv")
    print("Native guided/elastic", *(round(mean([r for r in native if r["method"] == m]), 4)
                                     for m in ("guided", "elastic")))
    ct = rows(root / "ct_test.csv")
    for m in ("mid_elastic", "half", "guided"):
        g = [r for r in ct if r["case"].endswith("_square") and r["method"] == m]
        measurable = [r for r in g if int(r["nonzero_ref_pixels"])]
        check(len(g) == 12 and len(measurable) == 11, m)
        print("old CT", m, "n", len(measurable), "NCC", round(mean(measurable, "ct_ncc"), 5),
              "intensity MAE", round(mean(measurable, "ct_mae"), 5))
    first = index(rows(a.study / "screen.csv"))
    check(len(first) == 38, "first screen")
    expected = {c for (c, m), r in first.items() if m == "guided" and r["split"] == "test"}
    check(expected == {r["case"] for r in ct} and len(expected) == 15, "screen sample")
    for (c, m), row in first.items():
        if m == "guided" and row["split"] != "natural":
            check(row["mean_normal_um"] == hold[c, m]["mean_normal_um"] and
                  row["eligible"] == cross[c, m]["offer"] and
                  row["cross_any"] == cross[c, m]["cross_any"], c, "old scores")
    screen = defaultdict(dict)
    for r in rows(a.study / "sensitivity.csv"):
        k = tuple(float(r[j]) for j in ("penalty", "bend", "fraction"))
        c = r["case"]
        check(c not in screen[k], c, k)
        screen[k][c] = r
        if k[2] == 0 or k == (.025, .055, 1):
            check(first[c, "guided" if k[2] == 0 else "flow"]["mean_normal_um"]
                  == r["mean_normal_um"], c, k)
    check(len(screen) == 15 and all(set(s) == expected for s in screen.values()), "sensitivity")
    for kind in ("square", "panel"):
        ranked = sorted((mean([r for r in sub.values() if r["kind"] == kind]), k)
                        for k, sub in screen.items())
        print("screen", kind, "best two means and settings", ranked[:2])


def fresh_scores(data):
    for kind in ("interior", "panel"):
        ids = sorted(c for (c, m), r in data.items() if m == "flow" and
                     (r["kind"] == "interior") == (kind == "interior"))
        print("\n", kind, "(equal-case means in um)")
        for c in ids:
            b, f = data[c, "guided"], data[c, "flow"]
            check(b["local_hold"] == b["original_hold"] == f["original_hold"], c)
            for r in (b, f):
                check(str(not (r["original_hold"] or r["local_hold"])) == r["eligible"] and
                      (not int(r["cross_any"]) or r["local_hold"]), c)
        for m in METHODS:
            g = [data[c, m] for c in ids]
            print(m, f"N {mean(g):.6f} XYZ {mean(g, 'mean_xyz_um'):.6f}",
                  "n, >50/100/150, flips", *(sum(int(r[k]) for r in g) for k in
                  ("n", "over50", "over100", "over150", "flips_ref")),
                  "crossed cases/quads,total quads,reviews" if m in ("guided", "flow") else "",
                  *((sum(int(r["cross_any"]) > 0 for r in g), sum(int(r["cross_any"]) for r in g),
                     sum(int(r["quads"]) for r in g), sum(r["eligible"] == "True" for r in g))
                    if m in ("guided", "flow") else ()))
        delta = {c: float(data[c, "guided"]["mean_normal_um"]) - float(data[c, "flow"]["mean_normal_um"])
                 for c in ids}
        by_turn = sorted({c[:14] for c in ids})
        by_frame = sorted({c.rsplit("_", 1)[0] for c in ids})
        print("Better cases / frames / turns vs guided",
              sum(d > 0 for d in delta.values()),
              *(sum(fmean(delta[c] for c in ids if c.startswith(k)) > 0 for k in keys)
                for keys in (by_frame, by_turn)))
        print("median gain", round(median(delta.values()), 5), "adverse",
              [(c, round(d, 5)) for c, d in delta.items() if d < 0])
        for baseline in ("guided", "mid_elastic"):
            gains = {c: float(data[c, baseline]["mean_normal_um"]) -
                     float(data[c, "flow"]["mean_normal_um"]) for c in ids}
            reference = mean([data[c, baseline] for c in ids])
            leave_one = [fmean(v for c, v in gains.items() if not c.startswith(k)) for k in by_turn]
            print("gain vs", baseline, f"{fmean(gains.values()):.5f} um",
                  f"{100*fmean(gains.values())/reference:.3f}%",
                  "leave-one-turn-out range", round(min(leave_one), 5), round(max(leave_one), 5))
        print("Old holds retained despite local pass",
              [c for c in ids if data[c, "flow"]["original_hold"] and not data[c, "flow"]["local_hold"]])
        groups = {k: [c for c in ids if c.startswith(k)] for k in by_turn}
        groups["without PHerc1667"] = [c for c in ids if not c.startswith("PHerc1667")]
        groups["eligible"] = [c for c in ids if data[c, "flow"]["eligible"] == "True"]
        groups["all"] = ids
        for label, cases in groups.items():
            g = [data[c, "flow"] for c in cases]
            print(label, len(cases), "mid_elastic/guided/flow",
                  *(round(mean([data[c, m] for c in cases]), 5) for m in ("mid_elastic", "guided", "flow")),
                  "wins vs mid_elastic", sum(float(data[c, "mid_elastic"]["mean_normal_um"]) >
                                           float(data[c, "flow"]["mean_normal_um"]) for c in cases),
                  ">100 sites/cases", sum(int(r["over100"]) for r in g),
                  sum(int(r["over100"]) > 0 for r in g),
                  "max", round(max(float(r["max_normal_um"]) for r in g), 3))
            if label == "eligible":
                b = [data[c, "guided"] for c in cases]
                print("Eligible guided >100 sites/cases", sum(int(r["over100"]) for r in b),
                      sum(int(r["over100"]) > 0 for r in b),
                      "eligible flow >100 by case", [(r["case"], r["over100"]) for r in g if int(r["over100"])])
        maximum = [float(data[c, "flow"]["actual_max_voxels"]) for c in ids]
        print("Largest shift after float32 rounding", max(maximum), "cases >2.5", sum(x > 2.5 for x in maximum))


if __name__ == "__main__":
    options = args()
    verify_files(options)
    table = index(rows(options.study / "fresh.csv"))
    validate_windows(options, table)
    legacy_scores(options)
    fresh_scores(table)
