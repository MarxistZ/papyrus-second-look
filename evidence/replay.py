"""Independent follow-up replay, using the published geometry estimator as the system under test.

Run tables.py first to verify the local caches. No download or data writes.
SPDX-License-Identifier: MIT; see README.md for CC BY-NC 4.0 data terms.
"""
from __future__ import annotations

import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.spatial import KDTree

from numerics import (Footprint, GuideCheck, correction, crossings, ct_grid,
                      decision, errors, inner, normal, profiles)
from tables import (METHODS, NEW, OLD, PITCH, SHAPES, args, check, fresh_cases,
                    index, level, mesh, read, rows)


CONFLICT = {"PHerc0139_w036_000_conflict": (195, 39, 28, 26),
            "PHerc0139_w048_001_conflict": (182, 163, 38, 42),
            "PHerc0139_w048_002_conflict": (92, 79, 23, 32)}


def old_cases(target, sc, t, screen):
    for (name, method), row in screen.items():
        if method != "guided" or not name.startswith(f"{sc}_w{t:03}_"):
            continue
        if row["split"] == "natural":
            y, x, h, w = CONFLICT[name]
        else:
            y, x = int(row["row"]), int(row["col"])
            h, w = SHAPES[row["kind"]]
        mask = np.ones((h, w), bool)
        mask[:4] = False
        if row["kind"] != "panel":
            mask[-4:] = mask[:, :4] = mask[:, -4:] = False
        yield name, y, x, target[y:y+h, x:x+w].copy(), mask


def compare(row, actual, discrepancy):
    for k, v in actual.items():
        if isinstance(v, (int, str, bool)):
            check(str(v) == row[k], row["case"], row["method"], k, v, row[k])
        else:
            gap = abs(v-float(row[k]))
            discrepancy[k] = max(discrepancy[k], float(gap))
            check(gap < 1e-7, row["case"], row["method"], k, v, row[k], gap)


def guide_sets(cache, sc, t, step, solver):
    production, checks = [], []
    for u in (t-1, t+1):
        guide, spacing = mesh(cache, sc, u)
        check(step == spacing, "scale mismatch", sc, t, u)
        production.append(solver.Guide(guide, step))
        checks.append(GuideCheck(guide, step))
    return production, checks


class Audit:
    def __init__(self, options, solver):
        self.a = options
        self.solver = solver
        self.screen = index(rows(options.study / "screen.csv"))
        self.fresh = index(rows(options.study / "fresh.csv"))
        self.sensitivity = index([r for r in rows(options.study / "sensitivity.csv")
                                  if tuple(float(r[f]) for f in ("penalty", "bend", "fraction"))
                                  == (.005, .15, .5)])
        self.windows = {r["case"]: r["chunks"] for r in read(options.study / "windows.json")}
        self.cases = Counter()
        self.discrepancy = defaultdict(float)
        self.contacts = defaultdict(list)
        self.core = defaultdict(list)
        self.all_points = defaultdict(list)
        self.rows = defaultdict(list)
        self.strict = defaultdict(list)
        self.distinct = []

    def strict_support(self, kind, name, source, ref, hole, step, checks, base, sites, raw,
                       factor, pitch, original_hold, info, zeros):
        """Post hoc check: require every unsmoothed CT value on a ray to exceed 0.5."""
        flow, report, _ = correction(base, hole, sites, raw, factor, True, strict=True)
        score = errors(flow, ref, hole, pitch, step)
        cross = crossings(flow, hole, step, checks)
        reason = decision(source, flow, hole, step, checks, info["guided_ok"], cross["cross_any"])
        saved = self.fresh[name, "flow"]
        self.strict[kind].append((score["mean_normal_um"], score["over100"], cross["cross_any"],
                                  int(not (original_hold or reason)),
                                  int((not (original_hold or reason)) != (saved["eligible"] == "True"))))
        if zeros or abs(score["mean_normal_um"]-float(saved["mean_normal_um"])) > 1e-7:
            print("Raw cutoff sensitivity", name, "incident edges with zero", zeros,
                  "original/strict N", saved["mean_normal_um"], round(score["mean_normal_um"], 8),
                  report["status"])

    def run_turn(self, sc, t, new, footprint, union):
        data = self.fresh if new else self.screen
        cache = self.a.cache if new else self.a.old_cache
        target, step = mesh(cache, sc, t)
        guides, checks = guide_sets(cache, sc, t, step, self.solver)
        factor = 2 ** level(sc)
        tasks = fresh_cases(target, sc, t) if new else old_cases(target, sc, t, data)
        if new:
            # Include boundary vertices that cannot supply a guide normal.
            queries = np.concatenate([ref[m] for _, _, _, ref, m in fresh_cases(target, sc, t)])
            for u in (t-1, t+1):
                xyz, _ = mesh(cache, sc, u)
                dist, _ = KDTree(xyz[xyz[..., 2] > 0]).query(queries, workers=1)
                self.distinct.append((float(dist.min())*PITCH[sc], sc, t, u))
                del xyz
        for name, y, x, ref, m in tasks:
            # Construct a separate array using only unmasked values. No target
            # reference, CSV measurements or neighboring tasks enter either fit.
            source = np.full_like(ref, -1.)
            source[~m] = ref[~m]
            check((source[m] == -1).all() and np.all(ref[..., 2] > 0), name)
            pred, info = self.solver.estimate(source, m, step, guides, controls=new)
            base = pred["guided"]
            sites, chunks = ct_grid(base, factor)
            flag = 4 if new else (1 if data[name, "flow"]["split"] == "test" else 2)
            raw = profiles(cache / "ct" / sc / str(level(sc)), sites, chunks, footprint, flag,
                           name.rsplit("_", 1)[0] if new else None)
            flow, report, zero_edges = correction(base, m, sites, raw, factor, new)
            pred["flow"] = flow
            if new:
                check(len(chunks) == self.windows[name], name, "planned count")
                union.update(chunks)
                pred["half"] = (pred["elastic"]+pred["mid_elastic"])/2
                for k in ("elastic_ok", "mid_elastic_ok", "guided_ok"):
                    self.cases["nonconverged " + k] += int(not info[k])
                self.cases["supported edges touching a raw zero"] += zero_edges
                self.cases["profiles with any exact zero"] += int((raw == 0).any(-1).sum())
                self.cases["profiles"] += int(np.prod(raw.shape[:2]))
                self.cases["edges"] += report["edges"]
            else:
                check(len(chunks) == int(data[name, "flow"]["chunks"]), name, "old count")
                if flag == 1:
                    locked, _, _ = correction(base, m, sites, raw, factor, True)
                    compare(self.sensitivity[name, "flow"], errors(locked, ref, m, PITCH[sc], step),
                            self.discrepancy)
                    self.cases["locked sensitivity rows"] += 1
            if report["status"] == "no signal":
                check(base.tobytes() == flow.tobytes(), name)
                print(name, "no signal, unchanged, raw nonzero count", np.count_nonzero(raw))
            compare(data[name, "flow"], report, self.discrepancy)
            original_hold = ""
            for method in (METHODS if new else ("guided", "flow")):
                value = pred[method]
                row = data[name, method]
                check(source[~m].tobytes() == value[~m].tobytes(), name, "anchor", method)
                if name not in CONFLICT:
                    compare(row, errors(value, ref, m, PITCH[sc], step), self.discrepancy)
                    self.cases["fresh scored rows" if new else "screen scored rows"] += 1
                if method not in ("guided", "flow"):
                    continue
                cross = crossings(value, m, step, checks)
                reason = decision(source, value, m, step, checks, info["guided_ok"], cross["cross_any"])
                if method == "guided":
                    original_hold = reason
                compare(row, dict(**cross, local_hold=reason, original_hold=original_hold,
                                  eligible=not (original_hold or reason)), self.discrepancy)
                self.cases["fresh decisions" if new else "screen decisions"] += 1
            if new:
                kind = "interior" if name.endswith("interior") else "panel"
                self.strict_support(kind, name, source, ref, m, step, checks, base, sites, raw,
                                    factor, PITCH[sc], original_hold, info, zero_edges)
                for k, chart in (("reference", ref), ("mid_elastic", pred["mid_elastic"]),
                                 ("guided", base), ("flow", flow)):
                    hits = crossings(chart, m, step, checks)["cross_any"]
                    self.contacts[kind, k].append(hits)
                if kind == "panel":
                    for key, chart in (("guided", base), ("flow", flow)):
                        normal_err = abs(inner((chart.astype(float)-ref)*PITCH[sc], normal(ref.astype(float))))
                        # Exclude the free end row and both outside columns,
                        # leaving only two-sided differences in the reference.
                        self.core[key].append(normal_err[4:-1, 1:-1].mean())
                        self.rows[key].append(normal_err[4:].mean(axis=1))
                        self.all_points[key].append(normal_err[4:])
        print(sc, f"w{t:03}", "follow-up" if new else "screen", "matched", flush=True)

    def run(self):
        legacy = read(self.a.repair / "sha256.json")
        new = read(self.a.study / "scan-sha256.json")
        plans = read(self.a.study / "chunks.json")
        for sc, turns in OLD.items():
            shared = {tuple(map(int, k.split("/")[-3:])) for k in new.keys() & legacy.keys()
                      if k.startswith(sc+"/")}
            footprint = Footprint(shared)
            union = set()
            for t in turns + ([36, 48] if sc == "PHerc0139" else []):
                self.run_turn(sc, t, False, footprint, union)
            for t in NEW[sc]:
                self.run_turn(sc, t, True, footprint, union)
            check(union == {tuple(x) for x in plans[sc]}, sc, "CT union")
            footprint.report(sc)
        for k, n in (("fresh scored rows", 210), ("fresh decisions", 84), ("screen scored rows", 32),
                     ("screen decisions", 38), ("locked sensitivity rows", 15)):
            check(self.cases[k] == n, k, self.cases[k])
        print("Counts:", dict(self.cases))
        print("Max absolute discrepancies vs CSV:", dict(self.discrepancy))
        print("Min distance (um) between hidden references and sampled guide vertices", min(self.distinct))
        for kind, g in self.strict.items():
            a = np.array(g)
            print(kind, "raw cutoff sensitivity N, >100, crossed quads, reviews, changed eligibility",
                  a[:, 0].mean(), *a[:, 1:].sum(0).astype(int))
        for key, counts in self.contacts.items():
            print(*key, "crossed cases and quads", np.count_nonzero(counts), sum(counts))
        for k in self.core:
            print(k, "interior-of-panel N", np.mean(self.core[k]), "by distance from anchor",
                  np.mean(self.rows[k], axis=0).round(4))
        diff = np.array(self.all_points["guided"]) - np.array(self.all_points["flow"])
        print("Panel sites improved, worsened, tied:", (diff > 0).sum(), (diff < 0).sum(), (diff == 0).sum())
        print("Panels improved after removing the outer rows/columns:",
              int((np.array(self.core["guided"]) > np.array(self.core["flow"])).sum()))


if __name__ == "__main__":
    opt = args()
    sys.path.insert(0, str(opt.repair))
    import solver
    Audit(opt, solver).run()
