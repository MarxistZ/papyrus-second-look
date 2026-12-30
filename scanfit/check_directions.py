"""Matched-CT controls on disjoint windows; see DIRECTIONS.md for the fixed design."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from fresh_data import ROOT, SCANS, SELECTED, acquire
from fresh_test import requirements, assess
from profile_flow import locked
from benchmark import scores, write_csv
from crossings import count_crossings
from ct import Crop, LEVEL
from mesh import valid
from sampling import Case, load_triplet
from solver import estimate
from verify_output import indices

DATA = ROOT / "directions"
TURNS = json.loads((DATA/"triplets.json").read_text())
CAP = 3_200_000_000
KINDS = ("bottom", "top", "right", "left", "square", "strip")
METHODS = ("elastic", "mid_elastic", "guided")


def check_selection():
    expected = {"PHerc0139": [45, 58], "PHerc0172": [53, 62, 65, 74, 77, 86, 89]}
    if {s: d["targets"] for s, d in TURNS.items()} != expected:
        raise ValueError("Unexpected target chart")
    for sc, info in TURNS.items():
        used = set(SCANS[sc]["meshes"]) | set(SELECTED[sc]["meshes"])
        all_turns = [str(t + k) for t in info["targets"] for k in (-1, 0, 1)]
        if (len(set(all_turns)) != len(all_turns) or used.intersection(all_turns)
                or set(all_turns) != set(info["meshes"]) or SCANS[sc]["stride"] != 1):
            raise ValueError("Reused or unregistered winding")


def orient(window, kind):
    """Preserve coordinates in the scan frame; orient only the UV indices."""
    if kind in KINDS[:4]:
        view = window.transpose(1, 0, 2) if kind in ("left", "right") else window
        if kind in ("top", "left"):
            view = view[::-1]
        missing = np.ones((12, 21), bool)
        missing[:4] = False
        return view[-12:].copy(), missing
    if kind not in KINDS[4:]:
        raise ValueError(kind)
    mask = np.pad(np.ones((13, 13), bool), 4)
    if kind == "strip":
        y, x = np.mgrid[:21, :21]
        mask &= abs(y-x) <= 4
    return window.copy(), mask


def locations(chart, sc, turn, step):
    rng = np.random.default_rng(20261230 + int(sc[-4:])*1000 + turn)
    free = valid(chart)
    full = ndi.minimum_filter(free.astype("u1"), size=21, mode="constant")
    n = 0
    for r, c in rng.permutation(np.argwhere(full)-10):
        sl = np.s_[r:r+21, c:c+21]
        if not free[sl].all():
            continue
        free[sl] = False
        crop, mask = orient(chart[sl], KINDS[n])
        yield Case(sc, turn, n, KINDS[n], int(r), int(c), 1, step, crop, mask)
        n += 1
        if n == len(KINDS):
            return
    raise ValueError(f"Insufficient disjoint windows: {sc} w{turn:03}")


def predictions(cache, need_faces):
    check_selection()
    for sc, info in TURNS.items():
        for t in info["targets"]:
            chart, step, guides = load_triplet(cache, sc, t)
            faces = indices(cache, sc, t, step) if need_faces else None
            for case in locations(chart, sc, t, step):
                pred, state = estimate(case.source, case.missing, step, guides, controls=True)
                keys = set().union(*(requirements(sc, pred[m]) for m in METHODS))
                yield case, pred, state, keys, guides, faces
            del chart, guides, faces


def plan(cache, record=False):
    chunks = {sc: set() for sc in TURNS}
    windows = []
    for case, _, _, keys, _, _ in predictions(cache, False):
        chunks[case.scroll].update(keys)
        windows.append(dict(case=case.name, row=case.row, col=case.col, chunks=len(keys)))
    ordered = {sc: sorted(keys) for sc, keys in chunks.items()}
    count = sum(map(len, ordered.values()))
    mesh_bytes = sum(p.stat().st_size for p in cache.glob("*/*.tifxyz/*") if p.is_file())
    size = mesh_bytes + count*128**3
    print(f"{len(windows)} windows; {count} CT blocks; {size:,} bytes including meshes", flush=True)
    if len(windows) != 54 or size > CAP:
        raise ValueError("Case count or data budget exceeded")
    for name, obj in (("windows.json", windows), ("chunks.json", ordered)):
        path = DATA / name
        content = json.dumps(obj, indent=2) + "\n"
        if record:
            with path.open("x") as f:
                f.write(content)
        elif content != path.read_text():
            raise ValueError("Acquisition plan differs: " + name)


def evaluate(cache):
    rows = []
    for case, pred, info, keys, guides, faces in predictions(cache, True):
        ct = Crop(cache, case.scroll, keys)
        methods = {}
        for name in METHODS:
            base = pred[name]
            update, log = locked(base, case.missing, ct.sample, 2**LEVEL[case.scroll])
            methods[name] = (base, {})
            methods["flow" if name == "guided" else name+"_ct"] = (update, log)
        del ct
        # Controls are for scoring only and never exported as repairs. Apply
        # the production veto to both stages of the proposed method.
        original, cross = assess(case, pred["guided"], guides, info, faces)
        final, changed = assess(case, methods["flow"][0], guides, info, faces)
        for name, (grid, log) in methods.items():
            record = scores(case, name, grid)
            if name in ("guided", "flow"):
                base = name == "guided"
                record.update(**(cross if base else changed), original_hold=original,
                              local_hold=original if base else final,
                              eligible=not original and (base or not final))
            else:
                record.update(count_crossings(grid, case.missing, faces))
            record.update(log)
            record["fit_converged"] = info[("guided" if name == "flow" else name.removesuffix("_ct"))+"_ok"]
            rows.append(record)
        print(case.name, "hold" if original or final else "review", flush=True)
    if len(rows) != 54 * 6:
        raise ValueError("Incomplete comparison")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True, help="Separate cache for the four-direction test")
    p.add_argument("--fetch", action="store_true", help="Allow downloads of the pinned objects")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.out.exists() or args.out.is_symlink():
        p.error("Choose a new result path")
    kw = dict(directory=DATA, selected=TURNS, cap=CAP, fetch=args.fetch)
    acquire(args.cache, "mesh", **kw)
    plan(args.cache)
    acquire(args.cache, "scan", **kw)
    rows = evaluate(args.cache)
    write_csv(args.out, rows)


if __name__ == "__main__":
    main()
