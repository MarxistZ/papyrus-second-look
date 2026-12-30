# SPDX-License-Identifier: MIT
"""Locate the cells involved in each guide veto. Does not enter the fit or review."""
from __future__ import annotations

import numpy as np
from PIL import Image, ImageDraw

from natural import LocalCrop
from natural_plate import intersections
from real_extra_data import check
from real_extra_plate import (CYAN, GOLD, GREY, H, HOLD, LEFT, NAVY, PAD, PAPER, TILE, WIDTH,
                              overlay, save, text)
from crossings import quads, through
from ct import LEVEL, needed
from download import SCANS
from figures import grey
from mesh import read, valid
from sections import cut

SPLITS = (((0, 1, 2), (0, 2, 3)), ((0, 1, 3), (1, 2, 3)))
FLAGS = ("ac_ac", "ac_bd", "bd_ac", "bd_bd")


def hits(proposed, raw, step):
    """Enumerate intact native guide quads directly, without the spatial index."""
    v = valid(raw)
    keep = v[1:, 1:] & v[1:, :-1] & v[:-1, 1:] & v[:-1, :-1]
    corners = (raw[:-1, :-1], raw[1:, :-1], raw[1:, 1:], raw[:-1, 1:])
    for d in range(3):
        axis = [a[..., d] for a in corners]
        keep &= np.maximum.reduce(axis) > proposed[..., d].min()
        keep &= np.minimum.reduce(axis) < proposed[..., d].max()
    rr, cc = np.nonzero(keep)
    guide = np.stack([a[keep] for a in corners], axis=1)
    overlap = ((proposed.max(1)[:, None] > guide.min(1)) &
               (proposed.min(1)[:, None] < guide.max(1))).all(axis=-1)
    u, v = np.nonzero(overlap)
    a, b = proposed[u].astype(float)/step, guide[v].astype(float)/step
    flags = np.zeros((len(u), 4), bool)
    for i, first in enumerate(SPLITS):
        for j, second in enumerate(SPLITS):
            for p in first:
                for q in second:
                    x, y = a[:, p], b[:, q]
                    flags[:, 2*i+j] |= through(x, y) | through(y, x)
    for index in np.flatnonzero(flags.any(axis=1)):
        yield int(u[index]), int(rr[v[index]]), int(cc[v[index]]), flags[index]


def witnesses(inputs, trials):
    """Audit both stages and both guides for every proposal with a guide intersection."""
    for trial in trials:
        w, row, m = trial.window, trial.record, trial.mask
        if not (row["original_cross_any"] or row["local_cross_any"]):
            continue
        i, j = np.nonzero(m[1:, 1:] | m[1:, :-1] | m[:-1, 1:] | m[:-1, :-1])
        for stage, surface in trial.surfaces.items():
            proposed = quads(surface, m)
            found = np.zeros((len(proposed), 4), bool)
            for turn in (w.turn-1, w.turn+1):
                raw = read(inputs.mesh[w.scroll][turn])[0]
                for k, r, c, flags in hits(proposed, raw, 1/inputs.scale[w.scroll]):
                    found[k] |= flags
                    yield dict(case=w.name, stage=stage, local_row=int(i[k]), local_col=int(j[k]),
                               guide_turn=turn, guide_row=r, guide_col=c,
                               **dict(zip(FLAGS, map(int, flags), strict=True)))
                del raw
            counts = dict(ac=found[:, 0].sum(), bd=found[:, 3].sum(),
                          any=found.any(1).sum(), all=found.all(1).sum())
            check(all(row[stage+"_cross_"+k] == n for k, n in counts.items()),
                  "Guide intersections changed on direct recheck")


def crossing_view(inputs, trial, pairs, dest):
    """Post hoc: show a detected change of decision, using only the fit's CT."""
    w, r = trial.window, trial.record
    check(all(p["stage"] == "local" and p["case"] == w.name for p in pairs)
          and not r["ct_review"] and r["local_cross_any"], "Unexpected guide failure")
    turn, = {p["guide_turn"] for p in pairs}
    factor = 2**LEVEL[w.scroll]
    pitch = SCANS[w.scroll]["pitch_um"]*factor
    raw = read(inputs.mesh[w.scroll][turn])[0]
    rows, cols = [[p[k] for p in pairs] for k in ("guide_row", "guide_col")]
    guide = raw[min(rows)-6:max(rows)+8, min(cols)-6:max(cols)+8].astype(float)/factor
    check(valid(guide).all(), "Guide display patch has missing cells")
    base, local = [trial.surfaces[s].astype(float)/factor for s in ("original", "local")]
    axis = (base[-1]-base[3]).mean(0)[:2]
    axis /= np.linalg.norm(axis)
    rot = np.array([axis, [-axis[1], axis[0]]])
    y, x = np.mgrid[0:H, 0:TILE]
    mid = np.array([TILE-1, H-1])/2
    scale = 36/(TILE-1)
    pixels = (np.stack((x, y), axis=-1)-mid) @ rot * scale
    options = []
    for z in range(int(np.ceil(local[..., 2].min())), int(local[..., 2].max())+1):
        g = cut(guide, z)
        a, b = [cut(xyz, z, trial.mask) for xyz in (base, local)]
        hits0, hits = intersections(a, g), intersections(b, g)
        check(not len(hits0), "Unexpected pre-existing crossing in the display")
        if len(hits):
            options.append((z, g, a, b, hits))
    check(len(options) >= 3, "Expected three crossing sections")
    crop = LocalCrop(inputs, w.scroll, trial.chunks)
    selected, views = [], []
    for z, g, a, b, hits in (options[0], options[len(options)//2], options[-1]):
        center = hits.mean(0)
        xyz = np.dstack([center+pixels, np.full_like(x, z)])
        check(needed([xyz]) <= trial.chunks, "Unplanned guide illustration block")
        traces = [(pts-center) @ rot.T / scale + mid for pts in (g, a, b, hits)]
        views.append((crop.sample(xyz), *traces))
        selected.append(dict(z=z, center_xy=center.tolist(), crossings_xy=hits.tolist()))
    contrast = np.percentile([v[0] for v in views], [1, 99])
    top, gap = 158, 18
    foot = top + 3*(H+gap)
    image = Image.new("RGB", (WIDTH, foot+148), PAPER)
    pen = ImageDraw.Draw(image)
    text(pen, PAD, 22, f"{w.scroll}   /   w{w.turn:03}   /   A new guide crossing", 34, bold=True)
    text(pen, WIDTH-PAD, 28, "HOLD", 26, HOLD, right=True, bold=True)
    text(pen, PAD, 75, f"Start ({w.row}, {w.col}), {w.direction}    /    Level {LEVEL[w.scroll]}    /    "
         f"{pitch:.3f} microns per voxel    /    Affected quads: {r['original_cross_any']} before CT, "
         f"{r['local_cross_any']} after CT, out of {r['local_quads']}", 23, GREY)
    for x0, title in zip(LEFT, ("XY section", f"Geometry + w{turn:03}", f"CT half-step + w{turn:03}")):
        text(pen, x0, top-37, title, 26, bold=True, width=TILE)
    for n, (ct, g, a, b, hits) in enumerate(views):
        y0 = top+n*(H+gap)
        scan = grey(ct, contrast)
        image.paste(scan, (LEFT[0], y0))
        image.paste(overlay(scan, g, a, GOLD), (LEFT[1], y0))
        image.paste(overlay(scan, g, b, CYAN), (LEFT[2], y0))
        pen.rectangle((PAD, y0, PAD+106, y0+30), NAVY)
        text(pen, PAD+8, y0+6, f"Z {selected[n]['z']}", 19, PAPER)
        bar = (PAD+14, y0+H-15, PAD+14+round(100/pitch/scale), y0+H-15)
        pen.line(bar, NAVY, 7)
        pen.line(bar, PAPER, 3)
        for i, j in hits + [LEFT[2], y0]:
            for radius, colour, thickness in ((15, NAVY, 6), (14, "#ff8261", 4)):
                pen.ellipse((i-radius, j-radius, i+radius, j+radius), outline=colour, width=thickness)
    pen.rectangle((PAD, foot, WIDTH-PAD-1, foot+46), NAVY)
    for dx, label, ink in ((14, "Bar: 100 microns", PAPER), (240, f"White: w{turn:03}", PAPER),
                           (500, "Gold: geometry", GOLD), (745, "Turquoise: after CT", CYAN),
                           (1080, "Ring: crossing", "#ff9777")):
        text(pen, PAD+dx, foot+13, label, 21, ink)
    text(pen, PAD, foot+62, "First, middle and last crossing sections. The guide and proposals are numerical "
         "meshes. Physical sheet identity is unknown.", 21)
    text(pen, PAD, foot+106, "Vesuvius Challenge   /   CC BY-NC 4.0   /   scrollprize.org/data   /   "
         "Resampled CT and annotated chart sections", 19, GREY)
    return dict(case=w.name, decision=r["decision"], guide_turn=turn, ct_pitch_um=pitch,
                crossing_levels=[q[0] for q in options], sections=selected, right_xy=axis.tolist(),
                width_voxels=36, pixels=[TILE, H], contrast=contrast.tolist(), **save(image, dest))
