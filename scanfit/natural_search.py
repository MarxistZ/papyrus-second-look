"""Offline survey of actual chart endings and enclosed missing components."""
from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from fresh_data import REPAIR, ROOT, SELECTED
from benchmark import write_csv
from ct import LEVEL, jobs, needed
from download import NAMES, SCANS, digest, folder
from mesh import read, valid
from repair import parse_region


class Inputs:
    """Only the pinned cache objects; no download, inferred fill or cache merge."""

    def __init__(self, original, followup):
        self.mesh = {sc: {} for sc in SCANS}
        self.ct = {sc: {} for sc in SCANS}
        self.scale = {}
        self.inventory = {}
        sources = [
            (original, SCANS, [REPAIR / "sha256.json"]),
            (followup, SELECTED, [ROOT / f"{k}-sha256.json" for k in ("mesh", "scan")]),
        ]
        for cache, spec, manifests in sources:
            hashes = {}
            for path in manifests:
                hashes.update(json.loads(path.read_text()))

            def check(key, path):
                if path.is_symlink() or cache.resolve() not in path.resolve().parents:
                    raise ValueError("Unexpected cache path: " + key)
                expected = hashes.pop(key)
                if digest(path) != expected:
                    raise ValueError("Input digest failed: " + key)
                return expected

            for sc, desc in spec.items():
                if desc["volume"] != SCANS[sc]["volume"]:
                    raise ValueError("Mismatched chart registration")
                for name, prefix in desc["meshes"].items():
                    turn = int(name)
                    dest = folder(cache, sc, turn)
                    if turn in self.mesh[sc]:
                        raise ValueError("Ambiguous chart")
                    for file in NAMES:
                        check(prefix + file, dest / file)
                    scale = json.loads((dest / "meta.json").read_text())["scale"]
                    self.scale.setdefault(sc, scale[0])
                    if scale != [self.scale[sc]] * 2:
                        raise ValueError("Mixed or anisotropic chart scales")
                    self.mesh[sc][turn] = dest

                prefix = SCANS[sc]["ct"] + f"{LEVEL[sc]}/"
                indices = [tuple(map(int, k[len(prefix):].split("/")))
                           for k in hashes if k.startswith(prefix)]
                for coord, (key, path, size) in zip(sorted(indices), jobs(cache, sc, indices), strict=True):
                    if len(coord) != 3 or path.stat().st_size != size:
                        raise ValueError("Unexpected CT object: " + key)
                    sha = check(key, path)
                    if coord in self.ct[sc] and self.ct[sc][coord][1] != sha:
                        raise ValueError("CT cache disagreement")
                    self.ct[sc][coord] = (path, sha)
            if hashes:
                raise ValueError("Unrecognized manifest entries")

        for sc, charts in self.mesh.items():
            turns = sorted(charts)
            targets = [t for t in turns if t - 1 in charts and t + 1 in charts]
            self.inventory[sc] = dict(charts=len(charts), targets=targets,
                                      missing_neighbour=sorted(set(turns) - set(targets)),
                                      ct_chunks=len(self.ct[sc]))


@dataclass
class Window:
    scroll: str
    turn: int
    stride: int
    direction: str
    row: int
    col: int
    height: int
    width: int
    sites: int
    issue: str = ""
    run: int = 0
    start_in_run: int = 0
    run_length: int = 0
    anchors_cached: bool = False
    selected: bool = False

    @property
    def name(self):
        return (f"{self.scroll}_w{self.turn:03}_s{self.stride}_"
                f"r{self.row}_c{self.col}_{self.direction}")

    @property
    def panel(self):
        return self.direction != "inside"

    def local(self, xyz):
        """Index from the local (0,0) site, in native chart coordinates."""
        i, j = np.indices((self.height, self.width)) * self.stride
        if self.direction in ("up", "left"):
            i = -i
        if self.direction in ("left", "right"):
            i, j = j, i
        r, c = self.row + i, self.col + j
        if min(r.min(), c.min()) < 0 or r.max() >= len(xyz) or c.max() >= xyz.shape[1]:
            raise ValueError("Region outside the published chart")
        return xyz[r, c]

    def checked(self, xyz):
        raw = self.local(xyz)
        _, data, missing = parse_region(raw, (0, 0, self.height, self.width), self.panel)
        if missing.sum() != self.sites or not np.all(data[missing] == -1):
            raise ValueError("The recorded opening no longer matches the input")
        return data, missing


def starts(v, stride):
    """All rectangular 4+8 transitions, enforcing native occupancy between sites."""
    a, h, w = 3*stride + 1, 11*stride + 1, 20*stride + 1
    rows = len(v) - h + 1
    counts = np.pad(v.cumsum(axis=0, dtype=np.int32), ((1, 0), (0, 0)))
    last = counts[a:a+rows]
    full_then_empty = ((last - counts[:rows] == a) & (counts[h:] == last))
    across = np.pad(full_then_empty.cumsum(axis=1, dtype=np.int32), ((0, 0), (1, 0)))
    return np.nonzero(across[:, w:] - across[:, :-w] == w)


def edges(xyz, measured, enclosed, sc, t, stride, ct):
    """Do not allocate out-of-chart sentinels or blank observed positions."""
    for direction in ("down", "up", "right", "left"):
        transpose = direction in ("right", "left")
        reverse = direction in ("up", "left")
        v = measured.T if transpose else measured
        r, c = starts(v[::-1] if reverse else v, stride)
        if reverse:
            r = len(v) - 1 - r
        phase = (r % stride == 0) & (c % stride == 0)
        r, c = r[phase], c[phase]
        # The entire missing rectangle is connected. One pixel establishes
        # whether it belongs to the complement touching the chart boundary.
        z = r + (-4 if reverse else 4)*stride
        outside = ~(enclosed.T if transpose else enclosed)[z, c]
        r, c = r[outside], c[outside]
        gap = (np.diff(r) != 0) | (np.diff(c) != stride)
        boundaries = [0, *(np.flatnonzero(gap) + 1), len(r)]
        windows = []
        for run, (p, q) in enumerate(zip(boundaries, boundaries[1:]), 1):
            for k in range(p, q):
                row, col = (c[k], r[k]) if transpose else (r[k], c[k])
                win = Window(sc, t, stride, direction, int(row), int(col), 12, 21, 168,
                             run=run, start_in_run=int(k-p), run_length=int(q-p))
                data, m = win.checked(xyz)
                anchors = needed([data[~m] / 2**LEVEL[sc]])
                win.anchors_cached = anchors.issubset(ct)
                win.selected = bool(win.anchors_cached or (k-p) % 21 == 0 or k == q-1)
                windows.append(win)
        nr, nc = (np.array(v.shape) - 1) // stride + 1
        yield dict(scroll=sc, turn=t, stride=stride, direction=direction,
                   placements=int((nr - 11)*(nc - 20)),
                   pattern=int(phase.sum()), exterior=len(windows),
                   runs=0 if len(r) == 0 else len(boundaries)-1,
                   anchors_cached=sum(w.anchors_cached for w in windows),
                   selected=sum(w.selected for w in windows)), windows


def interiors(xyz, enclosed, sc, turn, ct):
    labels, count = ndi.label(enclosed, structure=np.ones((3, 3)))
    for num, (r, c) in enumerate(ndi.find_objects(labels, max_label=count), 1):
        sites = int(np.sum(labels[r, c] == num))
        w = Window(sc, turn, 1, "inside", r.start-4, c.start-4,
                   r.stop-r.start+8, c.stop-c.start+8, sites)
        try:
            if max(w.height, w.width) > 48:
                raise ValueError("Box exceeds 48 sites")
            data, m = w.checked(xyz)
        except ValueError as exc:
            w.issue = str(exc)
        else:
            w.anchors_cached = needed([data[~m] / 2**LEVEL[sc]]).issubset(ct)
            w.selected = True
        yield w


def survey(inputs, out):
    windows, counts, charts = [], [], []
    for sc, data in inputs.inventory.items():
        for turn in data["targets"]:
            xyz, _ = read(inputs.mesh[sc][turn])
            measured = valid(xyz)
            enclosed = ndi.binary_fill_holes(measured, structure=np.ones((3, 3))) & ~measured
            holes = list(interiors(xyz, enclosed, sc, turn, inputs.ct[sc]))
            chart = dict(scroll=sc, turn=turn, height=len(xyz), width=xyz.shape[1],
                         measured=int(measured.sum()), enclosed_sites=int(enclosed.sum()),
                         enclosed_components=len(holes), valid_boxes=sum(w.selected for w in holes))
            charts.append(chart)
            windows.extend(holes)
            for stride in dict.fromkeys([SCANS[sc]["stride"], 1]):
                for row, panels in edges(xyz, measured, enclosed, sc, turn, stride, inputs.ct[sc]):
                    counts.append(row)
                    windows.extend(panels)
            del xyz, measured, enclosed
        print(sc, len(data["targets"]), "targets;",
              sum(w.scroll == sc and w.panel for w in windows), "panel starts;",
              sum(w.scroll == sc and not w.panel for w in windows), "enclosed", flush=True)
    write_csv(out / "charts.csv", charts)
    write_csv(out / "directions.csv", counts)
    write_csv(out / "windows.csv", [{"case": w.name, **asdict(w)} for w in windows])
    plan = Path(__file__).with_name("NATURAL_PLAN.md")
    inventory = dict(plan_sha256=digest(plan), inputs=inputs.inventory,
                     total=len(windows), selected=sum(w.selected for w in windows))
    (out / "inventory.json").write_text(json.dumps(inventory, indent=2) + "\n")
    print(len(windows), "locations;", inventory["selected"], "selected", flush=True)
    return [w for w in windows if w.selected]


def arguments(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--original", type=Path, required=True, help="Original repair cache")
    p.add_argument("--followup", type=Path, required=True, help="Follow-up scanfit cache")
    p.add_argument("--out", type=Path, required=True, help="New directory, outside both caches")
    args = p.parse_args()
    if any(p.resolve() in args.out.resolve().parents for p in (args.original, args.followup)):
        p.error("Keep the output separate from both inputs")
    args.out.mkdir(parents=True, exist_ok=False)
    return Inputs(args.original, args.followup), args.out


if __name__ == "__main__":
    survey(*arguments(__doc__))
