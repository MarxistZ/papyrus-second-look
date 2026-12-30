"""Test the locked CT step on genuinely absent coordinates. Offline only."""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import groupby
import json

import numpy as np

from natural_search import Window, arguments, survey
from natural_target import screen_target
from fresh_test import locked, requirements
from benchmark import write_csv
from crossings import GuideFaces, count_crossings
from ct import CHUNK, LEVEL, SHAPE, Crop, grid
from download import SCANS
from mesh import read
from review import review
from solver import Guide, estimate

NATIVE_SHAPE = {**SHAPE, "PHerc1667": (37076, 15229, 15229)}


class LocalCrop(Crop):
    """Use the regular strict trilinear sampler over the verified cache union."""

    def __init__(self, inputs, sc, coords):
        cached = inputs.ct[sc]
        if not coords or not coords.issubset(cached):
            raise ValueError("Incomplete local CT request")
        indices = np.array(sorted(coords))
        self.scroll = sc
        self.offset = indices.min(axis=0)
        blocks = indices.max(axis=0) - self.offset + 1
        if blocks.prod() * CHUNK**3 > 850_000_000:
            raise ValueError("Reduce ROI size")
        self.volume = np.zeros(tuple(blocks*CHUNK), np.uint8)
        self.available = np.zeros(tuple(blocks), bool)
        for index in indices:
            ijk = index - self.offset
            dst = tuple(slice(i*CHUNK, (i+1)*CHUNK) for i in ijk)
            self.volume[dst] = np.fromfile(cached[tuple(index)][0], np.uint8).reshape((CHUNK,)*3)
            self.available[tuple(ijk)] = True


def pieces(xyz, halo):
    """Bound guide index construction. Two shared rows for normals, one for quads."""
    if xyz.shape[0]*xyz.shape[1] <= 4_000_000:
        yield xyz
        return
    step = 2_000_000 // xyz.shape[1]
    for first in range(0, len(xyz)-halo, step):
        yield xyz[first:first+step+halo]


class JoinedGuide:
    """Nearest interior vertex across a disjoint partition of the guide vertices."""

    def __init__(self, xyz, step):
        self.tiles = [Guide(chunk, step) for chunk in pieces(xyz, 2)]

    def project(self, points, normals):
        if len(self.tiles) == 1:
            return self.tiles[0].project(points, normals)
        closest = np.argmin([g.tree.query(points)[0] for g in self.tiles], axis=0)
        height = np.empty(closest.shape, float)
        confidence = np.empty_like(height)
        for i, tile in enumerate(self.tiles):
            keep = closest == i
            if keep.any():
                height[keep], confidence[keep] = tile.project(points[keep], normals[keep])
        return height, confidence


def face_indices(xyz, step):
    faces = [GuideFaces(chunk, step) for chunk in pieces(xyz, 1)]
    if sum(len(f.extra) for f in faces) > 500:
        raise ValueError("Many anomalously stretched guide faces")
    return faces


@dataclass
class Trial:
    window: Window
    mask: np.ndarray
    record: dict = field(default_factory=dict)
    chunks: set = field(default_factory=set)
    surfaces: dict = field(default_factory=dict)

    def assess(self, stage, source, result, step, guides, info):
        m = self.mask
        if not np.array_equal(result[~m].view("u4"), source[~m].view("u4")):
            raise ValueError("An observed vertex changed")
        tests = review(source, result, m, step, guides, info)
        shape = NATIVE_SHAPE[self.window.scroll]
        if (result < 0).any() or (result > np.array(shape[::-1])-1).any():
            tests["hold"] = append(tests["hold"], "outside registered scan")
        self.surfaces[stage] = result
        self.record.update({stage + "_" + k: v for k, v in tests.items()})

    def triangles(self, faces, error=""):
        for stage, surface in self.surfaces.items():
            try:
                if error:
                    raise ValueError(error)
                cross = count_crossings(surface, self.mask, faces)
                self.record.update({stage + "_" + k: v for k, v in cross.items()})
                reason = "guide crossing" if cross["cross_any"] else ""
            except ValueError as exc:
                reason = "unchecked triangles: " + str(exc)
            key = stage + "_hold"
            self.record[key] = append(self.record[key], reason)
        row = self.record
        row["geometry_pass"] = "original" in self.surfaces and not row["original_hold"]
        row["guide_ct_pass"] = bool(row["geometry_pass"] and not row.get("local_hold")
                                    and "local" in self.surfaces and row["ct_status"] == "proposed"
                                    and row["actual_max_voxels"] > 0)
        row.update(geometry_after_target=False, ct_review=False)


def append(reason, extra):
    return "; ".join(x for x in (reason, extra) if x)


def fit(w, xyz, step, guides, inputs):
    source, m = w.checked(xyz)
    sc = w.scroll
    factor = 2**LEVEL[sc]
    row = dict(case=w.name, scroll=sc, turn=w.turn, stride=w.stride, direction=w.direction,
               row=w.row, col=w.col, sites=w.sites, anchors_cached=w.anchors_cached,
               ct_status="unavailable")
    trial = Trial(w, m, row)
    try:
        proposals, info = estimate(source, m, step, guides)
        row.update(info)
        base = proposals["guided"]
        trial.assess("original", source, base, step, guides, info)
    except (ArithmeticError, ValueError, RuntimeError) as exc:
        row.update(original_hold="fit failed: " + str(exc), ct_status="fit failed")
        return trial
    points = grid(base / factor, 8)[0]
    if (points < 6).any() or (points + 7 >= np.array(SHAPE[sc][::-1])).any():
        row["ct_status"] = "outside CT margin"
        return trial
    trial.chunks = requirements(sc, base)
    missing = trial.chunks.difference(inputs.ct[sc])
    row.update(chunks=len(trial.chunks), missing_chunks=len(missing),
               missing_bytes=len(missing)*CHUNK**3)
    if missing:
        return trial
    if not w.anchors_cached:
        raise ValueError("Complete CT request without the anchor samples")
    ct = LocalCrop(inputs, sc, trial.chunks)
    shifted, report = locked(base, m, ct.sample, factor)
    row["ct_status"] = report.pop("status")
    row.update(report)
    trial.assess("local", source, shifted, step, guides, info)
    displacement = np.linalg.norm(shifted[m] - base[m], axis=1)*SCANS[sc]["pitch_um"]
    row.update(actual_mean_um=float(displacement.mean()), actual_max_um=float(displacement.max()))
    return trial


def assess_group(inputs, sc, turn, stride, windows):
    paths = inputs.mesh[sc]
    step = stride/inputs.scale[sc]
    xyz, _ = read(paths[turn])
    guides = [JoinedGuide(read(paths[t])[0][::stride, ::stride], step)
              for t in (turn-1, turn+1)]
    batch = [fit(w, xyz, step, guides, inputs) for w in windows]
    del guides, xyz
    # Release point indices before building whole-guide face indices.
    try:
        faces = []
        for t in (turn-1, turn+1):
            faces.extend(face_indices(read(paths[t])[0][::stride, ::stride], step))
    except ValueError as exc:
        for trial in batch:
            trial.triangles([], str(exc))
    else:
        for trial in batch:
            trial.triangles(faces)
    del faces
    # Post hoc: the original guide tests do not see another part of the
    # published target. Check every geometry pass and every complete CT fit.
    check = [t for t in batch if t.record["geometry_pass"] or "local" in t.surfaces]
    if check:
        screen_target(check, read(paths[turn])[0], 1/inputs.scale[sc])
    print(sc, f"w{turn:03}", f"s{stride}", "cases", len(batch), "geometry pass",
          sum(t.record["geometry_pass"] for t in batch), "covered",
          sum("local" in t.surfaces for t in batch), "CT review",
          sum(t.record["ct_review"] for t in batch), flush=True)
    return batch


def order(trial):
    w = trial.window
    return (not w.panel, w.stride != SCANS[w.scroll]["stride"], w.turn, w.row, w.col, w.direction)


def nomination(trials):
    """Select the planned example and/or the smallest eligible follow-up request."""
    initial = [t for t in trials if t.record["guide_ct_pass"]]
    eligible = [t for t in initial if t.record["ct_review"]]
    if initial:
        example = min(initial, key=order)
        yield "CT review" if example.record["ct_review"] else "HOLD: diagnostic only", example
    if not any(t.window.panel for t in eligible):
        panels = [t for t in trials if t.window.panel and t.chunks and t.record["missing_chunks"]]
        if panels:
            def priority(t):
                return (not t.record["geometry_after_target"], not t.record["geometry_pass"],
                        t.record["missing_chunks"], order(t))
            t = min(panels, key=priority)
            yield "missing CT" if t.record["geometry_after_target"] else "held example only", t


def requests(inputs, trials):
    for sc in inputs.inventory:
        for purpose, trial in nomination([t for t in trials if t.window.scroll == sc]):
            w = trial.window
            prefix = SCANS[sc]["ct"] + f"{LEVEL[sc]}/"

            def keys(chunks):
                return [prefix + "/".join(map(str, xyz)) for xyz in sorted(chunks)]

            missing = trial.chunks.difference(inputs.ct[sc])
            yield dict(purpose=purpose, case=w.name, scroll=sc, turn=w.turn,
                       direction=w.direction, native_row=w.row, native_col=w.col,
                       stride=w.stride, height=w.height, width=w.width, sites=w.sites,
                       geometry_hold=trial.record["original_hold"],
                       target_hold=trial.record.get("target_hold", "not reached"), level=LEVEL[sc],
                       bytes_per_chunk=CHUNK**3, missing_bytes=len(missing)*CHUNK**3,
                       required_chunks=len(trial.chunks), cached_keys=keys(trial.chunks-missing),
                       missing_keys=keys(missing))


def run(inputs, out):
    windows = survey(inputs, out)
    trials = []

    def group(w):
        return w.scroll, w.turn, w.stride

    for (sc, t, s), source in groupby(sorted(windows, key=group), group):
        trials.extend(assess_group(inputs, sc, t, s, source))
    if len({t.window.name for t in trials}) != len(windows):
        raise ValueError("Duplicate or missing case")
    write_csv(out / "trials.csv", [t.record for t in trials])
    examples = list(requests(inputs, trials))
    (out / "requests.json").write_text(json.dumps(examples, indent=2, allow_nan=False) + "\n")
    for item in examples:
        print(item["case"], item["purpose"], item["missing_bytes"], "bytes")
    return trials


if __name__ == "__main__":
    run(*arguments(__doc__))
