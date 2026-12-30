"""Replay the disjoint-window CT comparison offline. Read-only; no surface output.

SPDX-License-Identifier: MIT
Derived results: Vesuvius Challenge, CC BY-NC 4.0. See DIRECTION_AUDIT.md.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import KDTree

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--old-cache", type=Path, required=True, help="original repair cache")
    parser.add_argument("--cache", type=Path, required=True, help="seven-triplet cache")
    parser.add_argument("--directions-cache", dest="new", type=Path, required=True,
                        help="four-direction cache")
    options = parser.parse_args()
    options.repair, options.study = options.repo / "repair", options.repo / "scanfit"
    options.data = options.study / "directions"
    sys.path.insert(0, str(options.repo / "evidence"))

from numerics import (Footprint, GuideCheck, corners, correction, crossings, ct_grid,
                      decision, errors, normal, profiles, shape_test)
from replay import compare, old_cases
from tables import PITCH, check, index, mesh, read, rows, sha, shuffled, verify_files


TARGETS = {"PHerc0139": [45, 58], "PHerc0172": [53, 62, 65, 74, 77, 86, 89]}
SHAPE = {"PHerc0139": (20974, 6621, 6621), "PHerc0172": (20820, 6700, 9100)}
KINDS = ("bottom", "top", "right", "left", "square", "strip")
PAIRS = {"elastic": "elastic_ct", "mid_elastic": "mid_elastic_ct", "guided": "flow"}
SPARSE = {(z, y, 56) for z in (74, 75) for y in (26, 27)}


def verify(a):
    verify_files(a)  # Includes the original geometry protocol and both earlier caches.
    legacy = read(a.repair / "sha256.json")
    first = read(a.study / "mesh-sha256.json") | read(a.study / "scan-sha256.json")
    earlier = read(a.repair / "scans.json")
    seven = read(a.study / "triplets.json")
    spec = read(a.data / "triplets.json")
    blocks = read(a.data / "chunks.json")
    charts, ct = (read(a.data / f"{k}-sha256.json") for k in ("mesh", "scan"))
    check(set(spec) == set(blocks) == set(TARGETS), "specimens")
    previous = legacy | first
    check(len(set(charts.values())) == len(charts) and charts.keys().isdisjoint(previous)
          and set(charts.values()).isdisjoint(previous.values()), "reused mesh files")
    check(not (ct.keys() & first.keys()), "unexpected first follow-up overlap")
    zero = hashlib.sha256(bytes(128**3)).hexdigest()
    paths, shared = {}, {}
    for sc, turns in TARGETS.items():
        old, cfg = earlier[sc], spec[sc]
        needed = [str(t+d) for t in turns for d in (-1, 0, 1)]
        check(cfg["targets"] == turns and cfg["volume"] == old["volume"] and old["stride"] == 1
              and len(needed) == len(set(needed)) and set(needed) == set(cfg["meshes"])
              and not set(needed) & (old["meshes"].keys() | seven[sc]["meshes"].keys()), sc)
        for t, prefix in cfg["meshes"].items():
            check(prefix.startswith(sc + "/segments/") and f"-w{int(t):03}_" in prefix and
                  prefix.endswith(f"-on-{cfg['volume']}-{PITCH[sc]}um.tifxyz/"), sc, t)
            for file in ("meta.json", "x.tif", "y.tif", "z.tif"):
                paths[prefix + file] = a.new / sc / f"w{int(t):03}.tifxyz" / file
        shared[sc], fill = set(), set()
        for loc in blocks[sc]:
            check(len(loc) == 3 and all(0 <= b*128 < n for b, n in zip(loc, SHAPE[sc])), sc, loc)
            tail = "/".join(map(str, loc))
            k = old["ct"] + "0/" + tail
            paths[k] = a.new / "ct" / sc / "0" / tail
            check(paths[k].stat().st_size == 128**3, "raw block size", k)
            if ct[k] == zero:
                fill.add(tuple(loc))
            if k in legacy:
                check(ct[k] == legacy[k], "different CT bytes", k)
                shared[sc].add(tuple(loc))
        check(fill == (SPARSE if sc == "PHerc0172" else set()), sc, "zero blocks", fill)
    manifest = charts | ct
    check(paths.keys() == manifest.keys() and len(charts) == 108 and len(ct) == 1097, "coverage")
    root = a.new.resolve()
    for k, p in paths.items():
        check(not p.is_symlink() and root in p.resolve().parents and sha(p) == manifest[k], k)
    size = sum(p.stat().st_size for p in a.new.rglob("*") if p.is_file())
    check(size <= 3_200_000_000, "cache cap")
    print(len(charts), "mesh files;", len(ct), "CT blocks;", size, "cache bytes; scores SHA-256",
          sha(a.data / "scores.csv"), flush=True)
    return shared


def windows(chart, sc, t):
    """Summed-area selection and direct indices into the original 21 by 21 frame."""
    rng = np.random.default_rng(20261230 + int(sc[5:])*1000 + t)
    used = np.zeros(chart.shape[:2], bool)
    draw = shuffled(chart[..., 2] > 0, (21, 21), rng)
    for i, kind in enumerate(KINDS):
        r, c = next((y, x) for y, x in draw if not used[y:y+21, x:x+21].any())
        used[r:r+21, c:c+21] = True
        check((chart[r:r+21, c:c+21, 2] > 0).all(), sc, t, kind)
        if i < 4:
            u, v = np.indices((12, 21))
            y, x = ((9+u, v), (11-u, v), (v, 9+u), (v, 11-u))[i]
            mask = u >= 4
        else:
            y, x = np.indices((21, 21))
            mask = (abs(y-10) <= 6) & (abs(x-10) <= 6)
            if kind == "strip":
                mask &= abs(y-x) <= 4
        check(mask.sum() == (168, 168, 168, 168, 169, 97)[i], kind)
        yield f"{sc}_w{t:03}_{i:03}_{kind}", r, c, chart[r+y, c+x], mask


def masked(ref, m):
    src = np.full_like(ref, -1)
    src[~m] = ref[~m]
    src.flags.writeable = False
    return src


def prior(a, sc, shared, solver):
    """Only earlier blocks shared by key can contain matching level-zero voxels."""
    fp = Footprint(shared)
    if shared:
        screen = index(rows(a.study / "screen.csv"))
        spec = read(a.repair / "scans.json")[sc]
        seen = set()
        for t in spec["dev"] + spec["test"]:
            target, step = mesh(a.old_cache, sc, t)
            guides = [solver.Guide(mesh(a.old_cache, sc, u)[0], step) for u in (t-1, t+1)]
            for name, _, _, ref, m in old_cases(target, sc, t, screen):
                seen.add(name)
                pred, _ = solver.estimate(masked(ref, m), m, step, guides)
                sites, keys = ct_grid(pred["guided"], 1)
                check(len(keys) == int(screen[name, "flow"]["chunks"]), name)
                if keys & shared:
                    profiles(a.old_cache / "ct" / sc / "0", sites, keys, fp, 1)
                    print("Earlier shared blocks", name, sorted(keys & shared))
        check(seen == {r["case"] for r in screen.values() if r["scroll"] == sc}, sc, "screen coverage")
    return fp


def sparse_rays(sites, raw, keys, name, method):
    """Check the Cartesian product of low/high block indices at each depth."""
    n = normal(sites)
    p = np.stack([sites + d*n for d in np.arange(-6., 7.)], axis=2)
    lower = np.floor(p[..., ::-1]).astype(int)
    lo, hi = lower // 128, (lower+1) // 128
    touched = np.logical_or.reduce([((lo <= k) & (hi >= k)).all(-1) for k in keys])
    rays = touched.any(-1)
    ok = (gaussian_filter1d(raw, .85, axis=-1, mode="nearest") > .5).all(-1)
    print(name, method, "sparse depth samples / rays / supported rays",
          touched.sum(), rays.sum(), (rays & ok).sum())
    check(not (rays & ok).any() and not raw[touched].any(), name, method, "sparse support")


def combine_starts(fp, keys, name):
    """Keep one packed union per window; also count voxels shared by all three starts."""
    common = 0
    for k in keys:
        users = fp.frames.get(k, {})
        masks = [users.pop((name, b)) for b in PAIRS if (name, b) in users]
        if masks:
            users[name] = np.bitwise_or.reduce(masks)
        if len(masks) == len(PAIRS):
            common += int(np.bitwise_count(np.bitwise_and.reduce(masks)).sum())
    check(common > 0, name, "no common stencil voxels within window")
    return common


def stencils(sc, fp, planned, fill):
    common = fp.visited[1] & fp.visited[4]
    check(common == fp.data.keys(), sc, "changed use of shared blocks")
    reused = sum(int(((v & 5) == 5).sum()) for v in fp.data.values())
    print(sc, "planned / sampled blocks", len(planned), len(fp.frames),
          "shared with screen: planned / sampled / voxels", len(fp.data), len(common), reused)
    counts = Counter()
    for k, names in sorted(planned.items()):
        users = fp.frames.get(k, {})
        seen = np.zeros(128**3 // 8, dtype="u1")
        twice = seen.copy()
        for bits in users.values():  # Three starts already ORed by window.
            twice |= seen & bits
            seen |= bits
        total = int(np.bitwise_count(seen).sum())
        duplicate = int(np.bitwise_count(twice).sum())
        counts.update(voxels=total, repeated=duplicate, sparse=total if k in fill else 0)
        if len(names) > 1 or k in fill or k in fp.data:
            print(k, "planned", sorted(names), "sampled windows / voxels / repeated",
                  len(users), total, duplicate)
    print(sc, dict(counts))
    check(not reused and not counts["repeated"], sc, "shared profile voxels")


def neighbors(cache, sc, t, step, solver):
    guides, checks, wide = [], [], []
    for u in (t-1, t+1):
        xyz, spacing = mesh(cache, sc, u)
        check(step == spacing, sc, t, u, "scale")
        guides.append(solver.Guide(xyz, step))
        g = GuideCheck(xyz, step)
        checks.append(g)
        delta = g.faces - g.faces.mean(1, dtype=float)[:, None]
        large = (np.sum(delta**2, axis=2) > (2*step)**2).any(1)
        if large.any():
            print(sc, f"guide w{u:03}", "stretched / intact", large.sum(), len(large))
            wide.append((g.lo[large], g.hi[large]))
    return guides, checks, wide


def proximity(cache, sc, t, tasks):
    """Post-fit only. Include guide boundaries that cannot supply a tangent plane."""
    hidden = np.concatenate([ref[m] for _, _, _, ref, m in tasks])
    distances = np.full(len(hidden), np.inf)
    for u in (t-1, t+1):
        xyz, _ = mesh(cache, sc, u)
        d, _ = KDTree(xyz[xyz[..., 2] > 0]).query(hidden, workers=1)
        distances = np.minimum(distances, d)
    check(distances.min() > 0, sc, t, "duplicated hidden vertex in a guide")
    print(sc, f"w{t:03}", "nearest guide um / sites within one voxel",
          distances.min()*PITCH[sc], (distances < 1).sum(), flush=True)


def starts(solver, src, m, step, guides):
    """Check the elastic control with a direct call that has no guide inputs."""
    seed = solver.patch_start(src, m, step)
    z = np.zeros(m.shape)
    free, _, ok = solver.elastic_fit(seed, m, normal(seed), z, z, solver.local_metric(seed, m))
    pred, info = solver.estimate(src, m, step, guides, controls=True)
    check(ok == info["elastic_ok"] and (free[m]*step).astype("f4").tobytes() ==
          pred["elastic"][m].tobytes(), "guide-free control")
    return pred, info


def replay(a, solver, shared):
    plans, windows_seen, results = {}, [], []
    stats, contacts = Counter(), Counter()
    for sc, turns in TARGETS.items():
        fp = prior(a, sc, shared[sc], solver)
        fill = SPARSE if sc == "PHerc0172" else set()
        planned = defaultdict(set)
        used = []
        for t in turns:
            chart, step = mesh(a.new, sc, t)
            tasks = list(windows(chart, sc, t))
            guides, checks, wide = neighbors(a.new, sc, t, step, solver)
            for name, r, c, ref, m in tasks:
                used.append(ref.reshape(-1, 3))
                src = masked(ref, m)
                pred, info = starts(solver, src, m, step, guides)
                keys, logs = set(), {}
                for base, method in PAIRS.items():
                    sites, blocks = ct_grid(pred[base], 1)
                    check((sites >= 6).all() and (sites+7 < SHAPE[sc][::-1]).all(), name, base)
                    keys.update(blocks)
                    raw = profiles(a.new / "ct" / sc / "0", sites, blocks, fp, 4, (name, base))
                    if blocks & fill:
                        sparse_rays(sites, raw, blocks & fill, name, method)
                    pred[method], log, zeros = correction(pred[base], m, sites, raw, 1, True)
                    check(log["status"] == "proposed" and log["actual_max_voxels"] <= 2.51,
                          name, method, "unexpected CT status or displacement")
                    logs[method] = log
                    stats.update(rays=raw.shape[0]*raw.shape[1], zero_rays=int((raw == 0).any(-1).sum()),
                                 edges=log["edges"], supported_edges_with_raw_zero=zeros)
                stats["voxels_common_to_three_starts"] += combine_starts(fp, keys, name)
                for k in keys:
                    planned[k].add(name)
                windows_seen.append(dict(case=name, row=r, col=c, chunks=len(keys)))
                kind = name.rsplit("_", 1)[-1]
                task = "edge" if kind in KINDS[:4] else "interior"
                holds = {}
                for method in ("reference", "elastic", "elastic_ct", "mid_elastic",
                               "mid_elastic_ct", "guided", "flow"):
                    value = ref if method == "reference" else pred[method]
                    check(value[~m].tobytes() == src[~m].tobytes() and np.isfinite(value).all(), name, method)
                    q = corners(value)[corners(m).any(-1)]
                    for lo, hi in wide:
                        check(not ((lo < q.max((0, 1))) & (hi > q.min((0, 1)))).all(1).any(),
                              name, method, "stretched guide box near proposal")
                    cross = crossings(value, m, step, checks)
                    if method == "reference":
                        contacts[task, "cases"] += int(cross["cross_any"] > 0)
                        contacts[task, "quads"] += cross["cross_any"]
                        flips = shape_test(ref, ref.astype(float), m, step)[-1]
                        if flips:
                            print("Reference triangle reversals", name, flips)
                        continue
                    base = "guided" if method == "flow" else method.removesuffix("_ct")
                    ok = info[base + "_ok"]
                    record = dict(case=name, scroll=sc, turn=t, kind=kind, row=r, col=c, stride=1,
                                  method=method, n=int(m.sum()), fit_converged=ok, **cross,
                                  **errors(value, ref, m, PITCH[sc], step), **logs.get(method, {}))
                    if base == "guided":
                        holds[method] = decision(src, value, m, step, checks, ok, cross["cross_any"])
                        record.update(original_hold=holds["guided"], local_hold=holds[method],
                                      eligible=not any(holds.values()))
                    results.append(record)
            del guides, checks
            proximity(a.new, sc, t, tasks)
        used = np.concatenate(used)
        check(len(np.unique(used, axis=0)) == len(used), sc, "repeated target coordinates")
        plans[sc] = [list(k) for k in sorted(planned)]
        stencils(sc, fp, planned, fill)
    check(windows_seen == read(a.data / "windows.json") and plans == read(a.data / "chunks.json"),
          "acquisition plan changed")
    print("CT support", dict(stats), "reference contacts", dict(contacts))
    return results


def audit(a, results):
    saved = index(rows(a.data / "scores.csv"))
    expected = index(results)
    check(saved.keys() == expected.keys() and len(saved) == 324, "case and method coverage")
    fields = set().union(*(r.keys() for r in results))
    gap = defaultdict(float)
    for key, row in saved.items():
        check(set(row) == fields, key, "CSV fields")
        compare(row, {k: expected[key].get(k, "") for k in fields}, gap)
    shifts = [float(r["actual_max_voxels"]) for r in results if "status" in r]
    print("Matched rows", len(saved), "maximum absolute discrepancy", max(gap.values()))
    print("CT updates / above nominal 2.5 / maximum applied", len(shifts),
          sum(s > 2.5 for s in shifts), max(shifts))
    for label, kinds in (("edge", KINDS[:4]), ("interior", KINDS[4:])):
        for base, ct in PAIRS.items():
            for method in (base, ct):
                group = [r for r in results if r["method"] == method and r["kind"] in kinds]
                print(label, method, "mean N / XYZ; sites >50/100/150; reversals; crossed cases / quads",
                      *(round(np.mean([r[k] for r in group]), 5) for k in ("mean_normal_um", "mean_xyz_um")),
                      *(sum(r[k] for r in group) for k in ("over50", "over100", "over150", "flips_ref")),
                      sum(r["cross_any"] > 0 for r in group), sum(r["cross_any"] for r in group))
                if base == "guided":
                    print("Local holds", Counter(r["local_hold"] or "pass" for r in group))
                    print("Passed locally, still held", [r["case"] for r in group
                          if not r["local_hold"] and r["original_hold"]])
                    print("Eligible >100", [(r["case"], r["over100"], round(float(r["max_normal_um"]), 3))
                          for r in group if r["eligible"] and r["over100"]])


if __name__ == "__main__":
    overlap = verify(options)
    sys.path.insert(0, str(options.repair))
    import solver
    audit(options, replay(options, solver, overlap))
