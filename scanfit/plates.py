# SPDX-License-Identifier: MIT
"""Offline, matched CT views of the locked half-step comparison. See PLATES.md."""
from __future__ import annotations

import argparse
import csv
from functools import lru_cache
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont, PngImagePlugin

from fresh_data import ROOT, SELECTED, all_files
from fresh_test import assess, locations, locked, requirements
from benchmark import scores
from ct import CHUNK, Crop, LEVEL, grid, jobs, needed, region_mask
from download import SCANS, digest
from sampling import load_triplet
from sections import cut
from solver import estimate, normals
from verify_output import indices


KINDS = ("interior", "top", "bottom")
METHODS = ("elastic", "mid_elastic", "half", "guided", "flow")
INPUTS = ("fresh.csv", "windows.json", "triplets.json", "chunks.json",
          "mesh-sha256.json", "scan-sha256.json")
SOURCE = "Vesuvius Challenge – CT Scans of Herculaneum Papyri. https://scrollprize.org/data"
LICENCE = "CC BY-NC 4.0 https://creativecommons.org/licenses/by-nc/4.0/"
CREDIT = ("Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, "
          "Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, "
          "Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales.")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cohort():
    """Recover schedule order independently of CSV row ordering; keep all holds."""
    planned = json.loads((ROOT / "windows.json").read_text())
    order = [f"{sc}_w{t:03}_{i:03}_{k}" for sc in sorted(SELECTED)
             for t in sorted(SELECTED[sc]["targets"]) for i in range(2) for k in KINDS]
    require(len(order) == 42 and order == [w["case"] for w in planned], "Unexpected schedule")
    with (ROOT / "fresh.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    data = {(r["case"], r["method"]): r for r in rows}
    require(len(rows) == len(data) == 210 and
            data.keys() == {(n, m) for n in order for m in METHODS}, "Incomplete comparison")
    cases = {}
    for window in planned:
        name = window["case"]
        sc, turn, _, kind = name.split("_")
        for method in METHODS:
            r = data[name, method]
            require(all(int(r[k]) == window[k] for k in ("row", "col", "stride")) and
                    (r["scroll"], int(r["turn"]), r["kind"]) == (sc, int(turn[1:]), kind)
                    and int(r["n"]) == (169 if kind == "interior" else 168)
                    and 0 <= float(r["mean_normal_um"]) <= float(r["max_normal_um"]) < np.inf,
                    "Inconsistent case: " + name)
        a, b = data[name, "guided"], data[name, "flow"]
        require(a["original_hold"] == a["local_hold"] == b["original_hold"] and
                a["eligible"] == str(not a["local_hold"]) and
                b["eligible"] == str(not (a["local_hold"] or b["local_hold"])),
                "Inconsistent veto: " + name)
        cases[name] = (a, b)
    return cases


def change(pair):
    a, b = pair
    return float(b["mean_normal_um"]) - float(a["mean_normal_um"])


def select(cases):
    edges = [n for n, (_, b) in cases.items() if b["kind"] != "interior"]
    chosen = []
    for sc in sorted(SELECTED):
        first = next(n for n in edges if cases[n][1]["scroll"] == sc
                     and cases[n][1]["eligible"] == "True")
        chosen.append((first, "First eligible edge on this scroll"))
    # max() keeps the first scheduled case in a tie.
    chosen += [(max(edges, key=lambda n: change(cases[n])), "Largest increase among 28 edges"),
               (max(cases, key=lambda n: change(cases[n])), "Largest increase among all 42 cases"),
               (next(n for n in edges if cases[n][1]["original_hold"] and not cases[n][1]["local_hold"]),
                "First held edge to pass after the CT step")]
    require(len(set(n for n, _ in chosen)) == 6, "Selection changed")
    return dict(zip("ABCDEF", chosen, strict=True))


def verify_inputs(cache):
    """Read and hash the frozen inputs sequentially. No fetch or cache writes."""
    blank = hashlib.sha256(bytes(CHUNK**3)).hexdigest()
    for phase in ("mesh", "scan"):
        expected = json.loads((ROOT / f"{phase}-sha256.json").read_text())
        for key, path, limit in all_files(cache, phase):
            if phase == "scan":
                require(path.stat().st_size == limit and expected[key] != blank,
                        "Incomplete or blank chunk: " + key)
            require(cache in path.resolve().parents and not path.is_symlink() and
                    path.stat().st_size <= limit and digest(path) == expected.pop(key),
                    "Wrong cached input: " + key)
        require(not expected, "Incomplete manifest: " + phase)


def replay(cache, pair):
    """Fit exactly once on masked inputs. Only then score and check the vetoes."""
    a, b = pair
    sc, turn = a["scroll"], int(a["turn"])
    chart, step, guides = load_triplet(cache, sc, turn)
    c = next(c for c in locations(chart, sc, turn, step) if c.name == a["case"])
    require((c.row, c.col, c.stride) == tuple(int(a[k]) for k in ("row", "col", "stride")),
            "Window moved: " + c.name)
    fit, status = estimate(c.source, c.missing, step, guides)
    base = fit["guided"]
    requested = requirements(sc, base)
    crop = Crop(cache, sc, requested)
    flow, report = locked(base, c.missing, crop.sample, 2**LEVEL[sc])
    del crop
    require(report["status"] == b["status"] and
            abs(report["actual_max_voxels"] - float(b["actual_max_voxels"])) < .01,
            "Half-step differs: " + c.name)
    faces = indices(cache, sc, turn, step)
    errors = []
    ref = c.xyz.astype(float)
    for surface, row in ((base, a), (flow, b)):
        hold, cross = assess(c, surface, guides, status, faces)
        result = scores(c, row["method"], surface)
        require(hold == row["local_hold"] and all(v == int(row[k]) for k, v in cross.items())
                and all(result[k] == int(row[k]) for k in ("over100", "flips_ref"))
                and all(abs(result[k] - float(row[k])) < .01 for k in
                        ("mean_normal_um", "p95_normal_um", "max_normal_um", "mean_xyz_um")),
                "Score or review mismatch: " + c.name)
        e = np.abs(np.sum((surface - ref) * normals(ref), axis=-1)) * SCANS[sc]["pitch_um"]
        require(abs(e[c.missing].mean() - result["mean_normal_um"]) < 1e-8 and
                np.array_equal(surface[~c.missing].view("u4"), c.xyz[~c.missing].view("u4")),
                "Error map or anchors changed: " + c.name)
        errors.append(e)
    return c, (base, flow, c.xyz), errors, requested


# Surface pixels include both end vertices. CT and overlays use the same centres.
SUB = 22
COL = 20 * SUB + 1
XY_H = 189
GAP, PAD = 18, 40
WIDTH = 3 * COL + 2 * GAP + 2 * PAD
LEFT = [PAD + i * (COL + GAP) for i in range(3)]


def section(c, points, uv, pitch, planned):
    """One XY plane and one transform for all methods. Geometry sets the view."""
    z = round(float(np.median(points[0][::SUB, ::SUB, 2][c.missing])))
    mask = region_mask(c.missing, uv)
    lines = [cut(p, z, mask) for p in points]
    xy = lines[0].reshape(-1, 2)
    mid = xy.mean(axis=0)
    _, _, axes = np.linalg.svd(xy - mid, full_matrices=False)
    col = (points[0][:, -1, :2] - points[0][:, 0, :2]).mean(axis=0)
    right = axes[0] * np.sign(axes[0] @ col)
    rotation = np.array([right, [-right[1], right[0]]])
    projected = (xy - mid) @ rotation.T
    centre = mid + (.5 * (projected.min(0) + projected.max(0))) @ rotation
    rows, cols = np.mgrid[:XY_H, :COL]
    middle = np.array([(COL - 1) / 2, (XY_H - 1) / 2])
    offsets = (np.stack([cols, rows], axis=-1) - middle) @ rotation
    skipped = {}
    for width in range(900, 399, -100):
        per_pixel = width / (pitch * COL)
        plane = np.dstack([centre + offsets * per_pixel, np.full(rows.shape, z)])
        missing = needed([plane]) - planned
        if not missing:
            break
        skipped[str(width)] = sorted(map(list, missing))
    else:
        raise ValueError("Insufficient common XY support: " + c.name)
    segments, rings = [], []
    for p, trace in zip(points, lines):
        xy = (trace - centre) @ rotation.T / per_pixel + middle
        visible = xy[(xy[..., 0] >= 0) & (xy[..., 0] <= COL-1)]
        require(len(visible) and np.all((visible[:, 1] > 0) & (visible[:, 1] < XY_H-1)),
                "Trace leaves XY detail: " + c.name)
        segments.append(xy)
        # Intersect the same triangles in chart coordinates to locate both
        # ends of this XY detail on its own surface rendering.
        pixels = cut(np.dstack([uv[1] * SUB, uv[0] * SUB, p[..., 2]]), z, mask)
        ends = []
        for x in (0, COL - 1):
            crossings = (xy[:, 0, 0] > x) != (xy[:, 1, 0] > x)
            require(crossings.sum() == 1, "Ambiguous cut endpoint: " + c.name)
            (a, b), (u, v) = xy[crossings][0], pixels[crossings][0]
            t = (x - a[0]) / (b[0] - a[0])
            require(0 < a[1] + t * (b[1] - a[1]) < XY_H - 1, "Cut outside view")
            ends.append(u + t * (v - u))
        rings.append(ends)
    view = dict(z=z, centre_xy=centre.round(6).tolist(), right_xy=right.round(8).tolist(),
                width_um=width, requested_width_um=900, height_px=XY_H, width_px=COL,
                unavailable_zyx_by_width_um=skipped)
    return plane, segments, rings, view


def check_samples(cache, scroll, points, image):
    """Cross-check XYZ order and interpolation against individual on-disk ZYX bytes."""
    h, w = image.shape
    for i, j in ((1, 2), (h//2, w//2), (h-3, w-4)):
        zyx = points[i, j, ::-1]
        cell = np.floor(zyx).astype(int)
        frac = zyx - cell
        value = 0.
        for corner in np.ndindex(2, 2, 2):
            coord = cell + corner
            weight = np.prod(np.where(corner, frac, 1-frac))
            _, path, _ = next(jobs(cache, scroll, [tuple(coord // CHUNK)]))
            with path.open("rb") as stream:
                stream.seek(int(np.ravel_multi_index(coord % CHUNK, (CHUNK,)*3)))
                value += weight * stream.read(1)[0]
        require(abs(value - float(image[i, j])) < 1e-4, "CT spot check failed: " + scroll)


def views(cache, c, surfaces, requested):
    level = LEVEL[c.scroll]
    factor = 2**level
    pitch = SCANS[c.scroll]["pitch_um"] * factor
    planned = set(map(tuple, json.loads((ROOT / "chunks.json").read_text())[c.scroll]))
    require(requested <= planned, "Unplanned fit chunks")
    points = []
    for s in surfaces:
        p, uv = grid(s / factor, SUB)
        require(np.array_equal(p[::SUB, ::SUB], s / factor), "Surface grid shifted")
        points.append(p.astype(float))
    plane, lines, rings, xy = section(c, points, uv, pitch, planned)
    chunks = needed([*points, plane])
    require(chunks <= planned, "Surface support changed: " + c.name)
    crop = Crop(cache, c.scroll, chunks)
    # Crop.sample rejects missing trilinear neighbours. No extrapolation.
    ct = [crop.sample(p) for p in [*points, plane]]
    require(all(np.isfinite(v).all() and v.max() > v.min() for v in ct), "No CT signal")
    for p, v in zip([*points, plane], ct):
        check_samples(cache, c.scroll, p, v)
    low, high = np.percentile(np.concatenate([v.ravel() for v in ct]), [1, 99])
    require(high > low, "Empty CT window")
    tiles = [Image.fromarray(np.rint(np.clip((v-low)/(high-low), 0, 1)*255).astype("u1"))
             for v in ct]
    meta = dict(level=level, pitch_um=pitch, xy=xy, chart_step_um=round(c.step*pitch/factor, 6),
                surface_shape=list(ct[0].shape), shared_window=[float(low), float(high)],
                zero_samples=[int((v == 0).sum()) for v in ct],
                fit_chunks=len(requested), display_chunks=len(chunks),
                display_only_zyx=sorted(map(list, chunks - requested)))
    return tiles, lines, rings, meta


PAPER, INK, MUTED, RULE = "#fafaf7", "#112c37", "#425c65", "#b4c8c7"
TEAL, RUST = "#00695e", "#9b3f17"
CYAN, HONEY, DARK = "#47ffe4", "#ffbf49", "#10181d"


@lru_cache(None)
def font(size):
    return ImageFont.load_default(size=size)


def label(draw, x, y, message, size=26, ink=INK, *, bold=False, align="l", limit=None):
    opts = dict(font=font(size), anchor=align + "t", stroke_width=int(bold))
    l, t, r, _ = draw.textbbox((x, y), message, **opts)
    require(l >= 0 and t >= 0 and r < WIDTH and (not limit or r-l <= limit),
            "Label exceeds bounds: " + message)
    draw.text((x, y), message, fill=ink, **opts)


def ruler(draw, y, pixels, caption):
    width = round(font(24).getlength(caption))
    end = WIDTH - PAD - width - 15
    start = end - round(pixels)
    draw.line((start, y+10, end, y+10), INK, 4)
    for x in (start, end):
        draw.line((x, y+4, x, y+16), INK, 3)
    label(draw, WIDTH-PAD, y, caption, 24, MUTED, align="r")


def trace_tile(raw, trace, ref):
    """Solid fit, dashed trace, with thin dark outlines on both bright and dark CT."""
    tile = raw.convert("RGB")
    for lines, color in ((trace, CYAN), (ref, HONEY)):
        if lines is None:
            continue
        for width, ink in ((5, DARK), (3, color)):
            mask = Image.new("L", (3*COL, 3*XY_H))
            pen = ImageDraw.Draw(mask)
            for seg in np.rint(3*lines + 1).astype(int):
                pen.line(tuple(seg.ravel()), 255, width*3)
            if color == HONEY:
                for x in range(0, 3*COL, 69):
                    pen.rectangle((x, 0, x+26, 3*XY_H-1), 0)
            tile.paste(ink, (0, 0, COL, XY_H), mask.resize(raw.size, Image.Resampling.BOX))
    return tile


def face_tile(raw, ends, interior):
    tile = raw.convert("RGB")
    draw = ImageDraw.Draw(tile)
    start = int(3.5 * SUB)
    stop = COL - 1 - start
    for dark, w in ((DARK, 4), ("white", 2)):
        for x in range(start if interior else 0, stop if interior else COL, 20):
            if interior:
                for y in (start, stop):
                    draw.line((x, y, min(x+10, stop), y), dark, w)
                    draw.line((y, x, y, min(x+10, stop)), dark, w)
            else:
                draw.line((x, start, min(x+10, COL-1), start), dark, w)
    for x, y in ends:
        draw.ellipse((x-7, y-7, x+7, y+7), outline=DARK, width=5)
        draw.ellipse((x-6, y-6, x+6, y+6), outline="white", width=3)
    return tile


def thermal(e, mask=None):
    rgb = np.array([[18, 47, 67], [26, 132, 143], [122, 192, 167],
                    [251, 211, 99], [199, 70, 33]])
    arr = np.stack([np.interp(e, [0, 15, 30, 60, 100], c) for c in rgb.T], axis=-1)
    if mask is not None:
        arr[~mask] = [222, 229, 227]
    return Image.fromarray(arr.astype("u1"))


def error_row(image, draw, y, c, errors, pair):
    label(draw, PAD, y, "Absolute error along the reference normal", 30, bold=True)
    label(draw, WIDTH-PAD, y+2, "Microns   /   gray = known sites", 25, MUTED, align="r")
    y += 48
    cell = 9 if c.kind == "interior" else 12
    w, h = cell*c.missing.shape[1], cell*c.missing.shape[0]
    for x, e, row in zip(LEFT, errors, pair):
        image.paste(thermal(e, c.missing).resize((w, h), Image.Resampling.NEAREST), (x, y))
        left = x + w + 19
        label(draw, left, y+2, "Mean", 23, MUTED)
        label(draw, left, y+34, f'{float(row["mean_normal_um"]):.2f}', 41, bold=True)
        label(draw, left, y+86, f'Peak  {float(row["max_normal_um"]):.1f}', 24, limit=COL-w-16)
        label(draw, left, y+119, f'>100:  {row["over100"]} sites', 23, limit=COL-w-16)
    x = LEFT[-1]
    d = change(pair)
    label(draw, x, y+2, f'Mean {"fell" if d < 0 else "rose"} by {abs(d):.2f}', 32,
          TEAL if d < 0 else RUST, bold=True, limit=COL)
    worse = int((errors[1][c.missing] > errors[0][c.missing]).sum())
    label(draw, x, y+47, f'{worse} of {c.missing.sum()} sites worsened', 25, limit=COL)
    image.paste(thermal(np.linspace(0, 100, COL)[None]).resize((COL, 17)), (x, y+92))
    for tick in (0, 15, 30, 60, 100):
        label(draw, x+round(tick*(COL-1)/100), y+119, str(tick) + ("+" if tick == 100 else ""),
              22, MUTED, align="l" if not tick else "r" if tick == 100 else "m")
    return y+h, worse


def footer(draw, y):
    draw.line((PAD, y, WIDTH-PAD, y), RULE, 2)
    label(draw, PAD, y+20, "Vesuvius Challenge  /  CC BY-NC 4.0  /  Modified CT and trace data", 21, MUTED)
    label(draw, WIDTH-PAD, y+20, "Sheet identity remains uncertain.", 21, MUTED, align="r")


def plate(cache, letter, reason, pair):
    c, surfaces, errors, requested = replay(cache, pair)
    tiles, lines, rings, info = views(cache, c, surfaces, requested)
    interior = c.kind == "interior"
    xy = info["xy"]
    level = info["level"]
    turn = {"interior": "Interior", "top": "Top edge", "bottom": "Bottom edge"}[c.kind]
    held = pair[1]["eligible"] == "False"
    height = tiles[0].height
    image = Image.new("RGB", (WIDTH, 1500), PAPER)
    draw = ImageDraw.Draw(image)
    label(draw, PAD, 31, f"{letter}   /   {c.scroll}   w{c.turn:03}   /   {turn}   {c.index:03}",
          41, bold=True, limit=940)
    state = "HOLD: prior " + pair[1]["original_hold"] if held else "Human review only"
    label(draw, WIDTH-PAD, 39, state, 28, RUST if held else MUTED, bold=True, align="r")
    label(draw, PAD, 91, f"{reason}   ·   {c.missing.sum()} hidden sites", 27, MUTED, limit=960)
    label(draw, WIDTH-PAD, 92, f'L{level}   /   {info["pitch_um"]:.3f} microns per voxel',
          25, MUTED, align="r")
    draw.line((PAD, 136, WIDTH-PAD, 136), RULE, 2)
    y = 203
    for i, title in enumerate(("Guided geometry", "CT half-step", "Hidden reference")):
        label(draw, LEFT[i], 155, title, 32, INK, bold=True)
        image.paste(face_tile(tiles[i], rings[i], interior), (LEFT[i], y))
    y += height + 16
    region = "inside dashes" if interior else "below dashes"
    direction = "up" if c.kind == "top" else "down"
    label(draw, PAD, y, f"Surface CT   ·   rows {direction}, columns right   ·   hidden {region}"
          "   ·   rings mark XY ends",
          24, MUTED, limit=980)
    ruler(draw, y, SUB*1000/info["chart_step_um"], "1 mm nominal")
    y += 62
    angle = np.degrees(np.arctan2(*xy["right_xy"][::-1]))
    label(draw, PAD, y, f'XY   /   Z {xy["z"]}   /   {angle:+.0f}° from +X', 28, bold=True, limit=440)
    for x, col, name in ((LEFT[1], CYAN, "Fit"), (LEFT[1]+155, HONEY, "Reference")):
        draw.line((x, y+11, x+52, y+11), DARK, 9)
        for j in range(0, 52, 19):
            draw.line((x+j, y+11, x+min(52, j+(11 if col == HONEY else 19)), y+11), col, 5)
        label(draw, x+66, y, name, 26)
    cropped = xy["width_um"] < xy["requested_width_um"]
    label(draw, LEFT[2], y, f'{xy["width_um"]/1000:.1f} mm {"crop" if cropped else "wide"}',
          24, RUST if cropped else MUTED)
    ruler(draw, y, COL*200/xy["width_um"], "0.2 mm")
    y += 43
    for i, x in enumerate(LEFT):
        tile = trace_tile(tiles[-1], lines[i] if i < 2 else None, lines[2])
        image.paste(tile, (x, y))
    y, worse = error_row(image, draw, y+XY_H+34, c, errors, pair)
    footer(draw, y+28)
    info.update(case=c.name, selection=reason, worse_sites=worse, eligible=not held,
                change_um=round(change(pair), 8), over100=[int(v["over100"]) for v in pair])
    return image.crop((0, 0, WIDTH, y+94)), info


def overview(cases, chosen):
    """Include every case; task columns within a window share source coordinates."""
    names = {n: k for k, (n, _) in chosen.items()}
    image = Image.new("RGB", (WIDTH, 1180), PAPER)
    draw = ImageDraw.Draw(image)
    label(draw, PAD, 32, "CT half-step vs. guided geometry", 45, bold=True)
    label(draw, WIDTH-PAD, 43, "All 42 cases   /   14 windows", 28, MUTED, align="r")
    label(draw, PAD, 98, "Change in mean absolute normal error, in microns   /   CT half-step minus geometry",
          29, MUTED)
    label(draw, PAD, 161, "Lower error", 26, TEAL, bold=True)
    label(draw, PAD+205, 161, "Higher error", 26, RUST, bold=True)
    for x, fill, what in ((510, INK, "Review only"), (755, PAPER, "Hold")):
        draw.ellipse((x, 162, x+19, 181), fill=fill, outline=INK, width=3)
        label(draw, x+33, 160, what, 26)
    label(draw, WIDTH-PAD, 160, "A to F: illustrated cases", 26, MUTED, align="r")
    label(draw, PAD, 227, "Scroll", 27, bold=True)
    label(draw, 210, 227, "Turn / ID", 27, bold=True)
    zeros = [533, 882, 1231]
    for xx, title in zip(zeros, ("Top edge", "Bottom edge", "Interior")):
        label(draw, xx-27, 227, title, 27, bold=True, align="m")
        for tick in (-15, -10, -5, 0, 5):
            x = xx+10*tick
            draw.line((x, 300, x, 936), RULE if tick else MUTED, 1 if tick else 2)
            label(draw, x, 271, str(tick), 21, MUTED, align="m")
    for i, name in enumerate(list(cases)[::3]):
        sc, turn, idx, _ = name.split("_")
        y = 321 + i*45
        if i % 2 == 0:
            draw.line((PAD, y-22, WIDTH-PAD, y-22), RULE, 2)
        if i == 0 or sc != previous:
            label(draw, PAD, y-9, sc, 25, bold=True)
        previous = sc
        label(draw, 210, y-9, f"{turn} / {idx}", 24, MUTED)
        for xx, kind in zip(zeros, ("top", "bottom", "interior")):
            n = f"{sc}_{turn}_{idx}_{kind}"
            d = change(cases[n])
            x = xx+round(10*d)
            ink = TEAL if d < 0 else RUST
            draw.line((xx, y, x, y), ink, 5)
            fill = ink if cases[n][1]["eligible"] == "True" else PAPER
            draw.ellipse((x-9, y-9, x+9, y+9), fill=fill, outline=ink, width=3)
            label(draw, xx+142, y-9, f"{d:+.2f}", 23, ink, align="r")
            if n in names:
                label(draw, xx+156, y-9, names[n], 23, bold=True)
    edges = [v for v in cases.values() if v[1]["kind"] != "interior"]
    inner = [v for v in cases.values() if v[1]["kind"] == "interior"]
    for x, group, what in ((PAD, edges, "Edges"), (740, inner, "Interiors")):
        wins = sum(change(v) < 0 for v in group)
        eligible = sum(v[1]["eligible"] == "True" for v in group)
        a, b = [np.mean([float(v[i]["mean_normal_um"]) for v in group]) for i in (0, 1)]
        label(draw, x, 963, f"{what}: {a:.2f} to {b:.2f} microns", 30, bold=True)
        label(draw, x, 1007, f"{wins}/{len(group)} lower   ·   {eligible} eligible for review", 26)
    label(draw, PAD, 1064, "The three tasks in each window overlap or share anchors.", 25, MUTED)
    footer(draw, 1110)
    return image


def products(cache, cases, chosen):
    yield "index.png", overview(cases, chosen), {"cases": len(cases)}
    for letter, (name, reason) in chosen.items():
        image, info = plate(cache, letter, reason, cases[name])
        yield name+".png", image, info


def pixels(image):
    return hashlib.sha256(image.convert("RGB").tobytes()).hexdigest()


def save(image, path):
    meta = PngImagePlugin.PngInfo()
    for key, value in (("Source", SOURCE), ("Data authors", CREDIT), ("License", LICENCE),
                       ("Changes", "Masking, fitting, resampling, contrast adjustment and annotation.")):
        meta.add_itxt(key, value)
    with path.open("xb") as f:
        image.save(f, format="PNG", pnginfo=meta, optimize=True)


def run(cache, out, check):
    cases = cohort()
    chosen = select(cases)
    src = {k: digest(ROOT/k) for k in INPUTS}
    folder = out or check
    index = folder / "manifest.json"
    names = {"index.png", *(v[0]+".png" for v in chosen.values())}
    if check:
        record = json.loads(index.read_text())
        require(record["inputs"] == src and record["images"].keys() == names and
                record["images"]["index.png"]["cases"] == len(cases) and
                {p.name for p in folder.glob("*.png")} == names, "Manifest mismatch")
        for n, reason in chosen.values():
            meta = record["images"][n+".png"]
            a, b = cases[n]
            require(meta["case"] == n and meta["selection"] == reason and
                    meta["eligible"] == (b["eligible"] == "True") and
                    meta["change_um"] == round(change((a, b)), 8) and
                    meta["over100"] == [int(v["over100"]) for v in (a, b)] and
                    meta["level"] == LEVEL[a["scroll"]], "Case metadata mismatch: " + n)
        for name, entry in record["images"].items():
            path = folder/name
            require(digest(path) == entry["sha256"], "Wrong PNG: " + name)
            with Image.open(path) as im:
                require(im.format == "PNG" and im.info.get("License") == LICENCE and
                        im.info.get("Source") == SOURCE and
                        im.info.get("Data authors") == CREDIT and pixels(im) == entry["pixels"],
                        "Damaged PNG or missing credit: " + name)
        print("Checked schedule, input digests and seven credited PNGs.")
        if not cache:
            return
    if cache is None:
        raise ValueError("Rebuilding needs a populated --cache")
    cache = cache.resolve()
    require(cache != folder.resolve() and cache not in folder.resolve().parents, "Keep cache read-only")
    verify_inputs(cache)
    if out:
        folder.mkdir(parents=True, exist_ok=False)
    images = {}
    for name, image, info in products(cache, cases, chosen):
        path = folder/name
        if out:
            save(image, path)
        info.update(pixels=pixels(image), sha256=digest(path))
        if check:
            require(info == record["images"][name], "Reproduction mismatch: " + name)
        images[name] = info
        print(name, path.stat().st_size, "bytes", flush=True)
    if out:
        with index.open("x") as f:
            json.dump(dict(inputs=src, images=images), f, indent=2, allow_nan=False)
            f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="Existing locked follow-up cache, read-only")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path, help="New output directory")
    mode.add_argument("--check", type=Path, help="Check a release; add --cache to replay the fits")
    args = parser.parse_args()
    run(args.cache, args.out, args.check)
