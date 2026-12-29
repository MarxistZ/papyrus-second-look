"""CT evidence plates. All panels for a case use the same transfer function."""
from __future__ import annotations

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi

from ct import profile_grid, region_mask
from download import SCANS
from solver import normals, dot

INK = "#162a34"
MUTED = "#47636c"
BG = "#f4f4ee"
TEAL = "#087b6a"
RUST = "#993914"
ACCENT = "#44f0d1"
GOLD = "#ffb959"
COL = 380
GAP = 16
MARGIN = 28
TITLES = {"vc": "VC3D loss", "plate": "Thin plate", "elastic": "Elastic",
          "mid_elastic": "Elastic midpoint", "half": "50:50 elastic blend", "guided": "Rim correction"}


def text(draw, pos, msg, size=17, fill=INK):
    draw.text(pos, msg, fill=fill, font=ImageFont.load_default(size=size))


def grey(a, bounds):
    low, high = bounds
    return Image.fromarray(np.uint8(np.clip((a-low) * 255 / max(1., high-low), 0, 255))).convert("RGB")


def heat(err, missing):
    # 0-150 microns: dark blue, cyan, yellow, vermilion.
    scale = [0, 25, 75, 150]
    anchors = np.array([[11, 34, 56], [31, 134, 152], [251, 215, 96], [220, 69, 35]])
    rgb = np.stack([np.interp(err, scale, col) for col in anchors.T], axis=-1).astype(np.uint8)
    rgb[~missing] = (222, 228, 224)
    return Image.fromarray(rgb)


def draw_section(raw, sec, xyz, mask, ref=None):
    image = raw.resize((COL*2, int(COL*.8)), Image.Resampling.BICUBIC)
    pen = ImageDraw.Draw(image)
    if ref is not None:
        for seg in sec.lines(ref, COL*2, mask):
            pen.line(tuple(seg.ravel()), fill=GOLD, width=3)
    for seg in sec.lines(xyz, COL*2):
        pen.line(tuple(seg.ravel()), fill=ACCENT, width=3)
    return image.resize((COL, int(COL*.4)), Image.Resampling.LANCZOS)


def render(case, pred, log, section, crop, out):
    conflict = case.kind == "conflict"
    first = "As published" if conflict else "Hidden reference"
    labels = ["ref", "vc", "plate", "mid_elastic", "half", "guided"]
    if "vc" not in pred:
        labels[1] = "elastic"
    pitch = SCANS[case.scroll]["pitch_um"]
    planes = {"ref": case.xyz, **pred}
    texture, e = {}, {}
    n = normals(case.xyz.astype(float))
    for method in labels:
        x = planes[method]
        xyz, h, uv = profile_grid(x, case.step, case.scroll)
        texture[method] = np.mean([crop.sample(xyz + offset*h) for offset in (-3., 0., 3.)], axis=0)
        e[method] = abs(dot((x-case.xyz) * pitch, n))
    mask = region_mask(case.missing, uv)
    edge = ndi.binary_dilation(mask, iterations=2) & ~mask
    frame = np.percentile(np.stack(list(texture.values())), [1, 99])
    blank = not np.any(texture["ref"][mask] > 0)
    section_raw = crop.sample(section.plane())
    raw = grey(section_raw, np.percentile(section_raw, [.5, 99.5]))
    height = round(COL * mask.shape[0] / mask.shape[1])
    width = len(labels) * (COL + GAP) - GAP + 2*MARGIN
    top = 144
    xy = top + height + 52
    heat_y = xy + int(.4*COL) + 60
    end = heat_y + 162
    image = Image.new("RGB", (width, end + 78), BG)
    pen = ImageDraw.Draw(image)
    status = "HOLD" if log["hold"] else "FOR REVIEW"
    what = {"conflict": "Existing order conflict", "panel": "One-sided extension", "square": "Hidden square"}[case.kind]
    text(pen, (MARGIN, 16), f"{case.scroll}    /    w{case.turn:03}    /    {what}", 30)
    text(pen, (width-282, 21), f"{status}     {case.index:03}", 21, RUST if log["hold"] else TEAL)
    info = (f"Grid origin ({case.row}, {case.col})   /   stride {case.stride}   /   {case.missing.sum()} sites   /   "
            f"{case.step * pitch:.1f} microns per step   /   registered CT, mean of depths -3, 0, +3 at this level   /   common contrast")
    text(pen, (MARGIN, 60), info, 18, MUTED)
    pen.line((MARGIN, 95, width-MARGIN, 95), fill="#b9cbc8", width=2)
    xy_label = (f"XY section  /  Z = {section.z} at level {int(np.log2(section.factor))}  /  "
                f"{section.width * section.factor * pitch / 1000:.2f} mm across  /  rotated in plane  /  "
                "turquoise: displayed mesh     gold: original within mask")
    text(pen, (MARGIN, xy-35), xy_label, 18, MUTED)
    caption = ("Normal change relative to published positions; no ground truth inside this region"
               if conflict else "Absolute error along the held-out normal; mask only")
    text(pen, (MARGIN, heat_y-37), caption, 18, MUTED)
    for col, method in enumerate(labels):
        x0 = MARGIN + col * (COL + GAP)
        text(pen, (x0, top-35), first if method == "ref" else TITLES[method], 21, TEAL if method == "guided" else INK)
        texture_rgb = np.array(grey(texture[method], frame))
        texture_rgb[edge] = (68, 240, 209)
        tile = Image.fromarray(texture_rgb).resize((COL, height), Image.Resampling.LANCZOS)
        line = ImageDraw.Draw(tile)
        one_mm = int(round(COL * 1000 / (case.step * pitch * (case.xyz.shape[1]-1))))
        line.line((14, height-15, 14+one_mm, height-15), fill="#111111", width=7)
        line.line((14, height-15, 14+one_mm, height-15), fill="white", width=3)
        image.paste(tile, (x0, top))
        overlay = draw_section(raw, section, planes[method], case.missing, None if col == 0 else case.xyz)
        image.paste(overlay, (x0, xy))
        if col > 0:
            err = e[method][case.missing]
            sz = (round(142 * mask.shape[1]/mask.shape[0]), 142)
            tile = heat(e[method], case.missing).resize(sz, Image.Resampling.NEAREST)
            image.paste(tile, (x0, heat_y))
            xt = x0 + sz[0] + 10
            text(pen, (xt, heat_y+12), "Mean", 16, MUTED)
            text(pen, (xt, heat_y+36), f"{err.mean():.1f} um", 20, TEAL if method == "guided" else INK)
            text(pen, (xt, heat_y+78), "Maximum", 16, MUTED)
            text(pen, (xt, heat_y+103), f"{err.max():.1f} um", 18)
        else:
            text(pen, (x0, heat_y+3), "Normal displacement (microns)", 17, MUTED)
            bar = np.linspace(0, 150, 300)[None, :]
            image.paste(heat(bar, np.ones_like(bar, bool)).resize((300, 17)), (x0, heat_y+38))
            for tick in (0, 25, 75, 150):
                text(pen, (x0 + tick*2, heat_y+61), str(tick) + ("+" if tick == 150 else ""), 15)
            text(pen, (x0, heat_y+100), "Surface bar: 1 mm nominal", 16, MUTED)
    caution = log["hold"] or "Human inspection required; no guarantee of sheet identity."
    if conflict and not log["hold"]:
        caution = "Layer identity unresolved. The proposed shift may follow another sheet."
    if blank:
        caution = "NO CT SIGNAL: masked scan region. Geometry retained; excluded from CT scores."
    if case.index == 5 and case.kind == "square":
        caution = "Supplementary window after an empty scan region. " + caution
    text(pen, (MARGIN, end), f"{status}   /   {caution}", 17, RUST if log["hold"] else TEAL)
    text(pen, (MARGIN, end+34), "CT and mesh: Vesuvius Challenge, CC BY-NC 4.0. Resampled, annotated comparisons. No text interpretation.", 16, MUTED)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    image.save(out / "figures" / f"{case.name}.png")
