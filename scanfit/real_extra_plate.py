# SPDX-License-Identifier: MIT
"""Matched CT views of natural gaps. All display samples use the fit's own blocks."""
from __future__ import annotations

from hashlib import sha256

import numpy as np
from PIL import Image, ImageDraw, ImageFont, PngImagePlugin
from scipy import ndimage as ndi

from natural import LocalCrop
from plates import CREDIT, LICENCE, SOURCE
from real_extra_data import check
from ct import LEVEL, SHAPE, needed
from download import SCANS, digest
from figures import grey
from sections import cut

PAPER, INK, GREY, RULE = "#fafaf7", "#102c38", "#425e65", "#bdccca"
GOLD, CYAN, NAVY, HOLD = "#ffc44d", "#44fddb", "#102b37", "#963608"
PAD, GAP, TILE, H = 30, 16, 441, 179
WIDTH = 2*PAD + 2*GAP + 3*TILE
LEFT = [PAD+i*(TILE+GAP) for i in range(3)]
PLANNED = {
    "PHerc0172_w068_s1_r602_c634_inside": "w068",
    "PHerc0172_w070_s1_r221_c38_inside": "w070",
    "PHerc0172_w059_s1_r25_c452_up": "w059",
    "PHerc1667_w012_s1_r960_c753_right": "w012",
}


def text(draw, x, y, msg, size=22, colour=INK, *, right=False, bold=False, width=WIDTH-2*PAD):
    opt = dict(font=ImageFont.load_default(size=size), anchor="rt" if right else "lt",
               stroke_width=int(bold))
    left, _, end, _ = draw.textbbox((x, y), msg, **opt)
    check(0 <= left and end < WIDTH and end-left <= width, "Label too long: " + msg)
    draw.text((x, y), msg, fill=colour, **opt)


def views(base, local, m, crop):
    """Only bilinear combinations supported entirely by known sites count as observed."""
    h, w = m.shape
    height = round((TILE-1)*(h-1)/(w-1)) + 1
    uv = np.mgrid[0:height, 0:TILE] * np.array([(h-1)/(height-1), (w-1)/(TILE-1)])[:, None, None]
    known = ndi.map_coordinates(m.astype(float), uv, order=1, mode="nearest") < 1e-10
    pts = [np.stack([ndi.map_coordinates(a, uv, order=1, mode="nearest") for a in xyz.transpose(2, 0, 1)],
                    axis=-1) for xyz in (base, local)]
    first, second = [crop.sample(p) for p in pts]
    check(np.array_equal(first[known], second[known]), "The CT at measured sites changed")
    return known, first, second


def section(base, local, m, trial, crop, pitch):
    """Fixed Z through the geometry. All three XY tiles share the same CT pixels."""
    z = round(float(np.median(base[m, 2])))
    touched = m[1:, 1:] | m[:-1, 1:] | m[1:, :-1] | m[:-1, :-1]
    known = np.concatenate([cut(base[i:i+2, j:j+2], z) for i, j in np.argwhere(~touched)])
    lines = [cut(x, z, m) for x in (base, local)]
    check(all(len(a) for a in lines), "No trace through the selected section")
    xy = lines[0].reshape(-1, 2)
    axis = np.linalg.svd(xy-xy.mean(0), full_matrices=False)[2][0]
    if axis[0] < 0:
        axis = -axis
    rot = np.array([axis, [-axis[1], axis[0]]])
    projected = xy @ rot.T
    center = .5*(projected.min(0) + projected.max(0)) @ rot
    rows, cols = np.mgrid[0:H, 0:TILE]
    mid = np.array([TILE-1, H-1])/2
    uv = (np.stack((cols, rows), axis=-1)-mid) @ rot
    for width in range(1200, 149, -50):
        per_px = width/(pitch*(TILE-1))
        pos = np.dstack((center+uv*per_px, np.full_like(cols, z)))
        if np.any(pos < 0) or np.any(pos >= np.array(SHAPE[trial.window.scroll][::-1])-1):
            continue
        if needed([pos]) <= trial.chunks:
            break
    else:
        raise ValueError("Insufficient registered XY coverage")
    coords = [(trace-center) @ rot.T / per_px + mid for trace in (known, *lines)]
    info = dict(z=z, center_xy=center.tolist(), right_xy=axis.tolist(), width_um=width,
                pixels=[TILE, H], bar_um=100)
    return crop.sample(pos), coords, info


def overlay(scan, observed, addition, colour):
    """Draw observed and proposed trace segments in the same section."""
    image = scan.copy()
    for segments, ink in ((observed, PAPER), (addition, colour)):
        mask = Image.new("L", (TILE*3, H*3))
        pen = ImageDraw.Draw(mask)
        for thickness, c in ((6, "#0d181f"), (3, ink)):
            mask.paste(0, (0, 0, TILE*3, H*3))
            for seg in np.rint(segments*3+1).astype(int):
                pen.line(tuple(seg.ravel()), fill=255, width=thickness*3)
            image.paste(c, (0, 0, TILE, H), mask.resize(scan.size, Image.Resampling.BOX))
    return image


def plate(inputs, trial, dest):
    w, r = trial.window, trial.record
    sc, m = w.scroll, trial.mask
    level = LEVEL[sc]
    pitch = SCANS[sc]["pitch_um"]*2**level
    base, local = [trial.surfaces[s].astype(float)/2**level for s in ("original", "local")]
    crop = LocalCrop(inputs, sc, trial.chunks)
    known, a, b = views(base, local, m, crop)
    xy, (trace, first, second), meta = section(base, local, m, trial, crop, pitch)
    limits = np.percentile(np.concatenate([x.ravel() for x in (a, b, xy)]), [1, 99])
    if limits[0] == limits[1]:
        limits = np.array([0., 255.])
    geom, flow, scan = [grey(x, limits) for x in (a, b, xy)]
    published = np.array(geom)
    published[~known] = [40, 70, 80]
    top = 157
    trans = top+geom.height+105
    foot = trans+H+18
    image = Image.new("RGB", (WIDTH, foot+145), PAPER)
    pen = ImageDraw.Draw(image)
    title = f"{sc}   /   w{w.turn:03}   /   " + ("Chart ending" if w.panel else "Enclosed opening")
    text(pen, PAD, 22, title, 34, bold=True, width=950)
    held = not r["ct_review"]
    no_signal = r["ct_status"] == "no signal"
    status = "HOLD   /   Insufficient CT signal" if no_signal else ("HOLD" if held else "Human review only")
    text(pen, WIDTH-PAD, 28, status, 26, HOLD if held else GREY, right=True, bold=True, width=436)
    origin = f"Start ({w.row}, {w.col})   /   {w.direction}   /   {m.size-w.sites} measured, {w.sites} absent"
    text(pen, PAD, 72, origin, 23, GREY, width=820)
    text(pen, WIDTH-PAD, 72, f"CT level {level}    /    {pitch:.3f} microns per voxel", 23, GREY, right=True)
    pen.line((PAD, 106, WIDTH-PAD, 106), RULE, 2)
    final = "Geometry retained" if no_signal else "CT half-step"
    for x, label, tile in zip(LEFT, ("Measured sites only", "Guided geometry", final),
                              (Image.fromarray(published), geom, flow), strict=True):
        text(pen, x, top-37, label, 26, bold=True, width=TILE)
        image.paste(tile, (x, top))
    text(pen, PAD, top+geom.height+13,
         "Surface CT   /   Blue-gray: interpolation needs a missing vertex.   All views share the same contrast.", 21, GREY)
    pen.line((PAD, trans-59, WIDTH-PAD, trans-59), RULE, 2)
    text(pen, PAD, trans-40, f"XY section   /   Z {meta['z']}", 24, bold=True)
    text(pen, LEFT[1], trans-38, "White: measured where visible", 21, GREY)
    text(pen, WIDTH-PAD, trans-38, f"{meta['width_um']} microns across", 21, GREY, right=True)
    image.paste(scan, (LEFT[0], trans))
    image.paste(overlay(scan, trace, first, GOLD), (LEFT[1], trans))
    image.paste(overlay(scan, trace, second, CYAN), (LEFT[2], trans))
    pen.rectangle((PAD, foot, WIDTH-PAD-1, foot+46), NAVY)
    length = round(100*(TILE-1)/meta["width_um"])
    pen.line((PAD+14, foot+23, PAD+14+length, foot+23), PAPER, 3)
    text(pen, PAD+27+length, foot+13, "100 microns", 21, PAPER)
    text(pen, LEFT[1]+10, foot+13, "Gold: geometry", 21, GOLD)
    text(pen, LEFT[2]+10, foot+13, "Turquoise: unchanged" if no_signal else "Turquoise: after CT", 21, CYAN)
    shift = f"Shift at absent sites: mean {r['actual_mean_um']:.2f}, max {r['actual_max_um']:.2f} microns."
    text(pen, PAD, foot+62, shift, 21)
    note = (f"No update: {r['gradient_edges']} of {r['edges']:,} profile edges above threshold."
            if no_signal else "The scan informed the fit. No reference at the gap.")
    text(pen, WIDTH-PAD, foot+62, note, 21, GREY, right=True)
    text(pen, PAD, foot+106, "Vesuvius Challenge   /   CC BY-NC 4.0   /   scrollprize.org/data   /   "
         "Resampled CT and annotated chart sections", 19, GREY)
    return dict(case=w.name, decision=r["decision"], xy=meta, contrast=limits.tolist(),
                ct_level=level, ct_pitch_um=pitch, surface_size=list(geom.size),
                nonzero_pixels=[int(np.count_nonzero(x)) for x in (a, b, xy)], **save(image, dest))


def save(image, dest):
    png = PngImagePlugin.PngInfo()
    for key, value in (("Source", SOURCE), ("License", LICENCE), ("Data authors", CREDIT),
                       ("Changes", "Cropping, fitting, resampling, contrast adjustment and annotation.")):
        png.add_itxt(key, value)
    with dest.open("xb") as f:
        image.save(f, format="PNG", pnginfo=png, optimize=True)
    return dict(sha256=digest(dest), rgb_sha256=sha256(image.tobytes()).hexdigest())


def draw(inputs, trials, out):
    by_name = {t.window.name: t for t in trials}
    chosen = dict(PLANNED)
    held = [t.window for t in trials if not t.record["ct_review"] and t.window.name not in chosen]
    if held:
        extra = min(held, key=lambda w: (w.scroll, w.turn, w.row, w.col, w.direction))
        chosen[extra.name] = "hold"
    return {name+".png": plate(inputs, by_name[case], out/(name+".png"))
            for case, name in chosen.items()}
