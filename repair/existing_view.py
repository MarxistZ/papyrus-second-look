"""Before/after CT for the one existing native opening eligible for review."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

from benchmark import compare
from ct import Crop, jobs, needed
from download import fetch_all
from figures import ACCENT, BG, MUTED, TEAL, grey, text
from mesh import valid
from sampling import load_triplet
from sections import cut


def sample_arrays(cache):
    sc = "PHerc0172"
    target, step, guides = load_triplet(cache, sc, 68)
    patch = target[602:611, 634:643].copy()
    mask = ~valid(patch)
    assert mask.sum() == 1 and mask[4, 4]
    result, info = compare(patch, mask, step, guides)
    if info["hold"]:
        raise ValueError("Unexpected change in review decision")
    candidates = [patch, result["plate"], result["guided"]]
    point = result["guided"][4, 4]
    z = round(float(point[2]))
    y, x = np.mgrid[-50:50, -90:90]
    xy = np.stack([x+point[0], y+point[1], np.full_like(x, z)], axis=-1)
    # Bilinear coordinates, blank every quad with any invalid measurement.
    uv = np.mgrid[0:161, 0:161] / 20
    arrays = []
    for xyz in candidates:
        tex = np.stack([ndi.map_coordinates(g, uv, order=1) for g in xyz.transpose(2, 0, 1)], axis=2)
        coverage = ndi.map_coordinates(valid(xyz).astype(float), uv, order=1) > .999999
        arrays.append((tex, coverage))
    chunks = needed([xy] + [tex[covered] for tex, covered in arrays])
    return sc, z, xy, candidates, arrays, chunks


def render(cache, out, fetch):
    sc, z, xy, candidates, arrays, chunks = sample_arrays(cache)
    if fetch:
        fetch_all(jobs(cache, sc, chunks), cache)
    crop = Crop(cache, sc, chunks)
    appearances = []
    for tex, covered in arrays:
        image = np.zeros(covered.shape, dtype=np.float32)
        image[covered] = crop.sample(tex[covered])
        appearances.append(image)
    limits = np.percentile(appearances[1:], [1, 99])
    raw = crop.sample(xy)
    section = grey(raw, np.percentile(raw, [1, 99])).resize((450, 250), Image.Resampling.BICUBIC)
    canvas = Image.new("RGB", (1430, 918), BG)
    pen = ImageDraw.Draw(canvas)
    text(pen, (24, 16), "PHerc0172    /    w068    /    One existing missing vertex", 28)
    text(pen, (24, 59), f"Row 606, column 638    /    registered CT, single depth    /    XY section at Z = {z}    /    common contrast", 18, MUTED)
    for i, title in enumerate(("Published opening", "Thin plate", "Rim correction")):
        left = 24 + 466*i
        text(pen, (left, 105), title, 22, TEAL if i == 2 else MUTED)
        img = np.array(grey(appearances[i], limits))
        img[~arrays[i][1]] = (36, 80, 95)
        canvas.paste(Image.fromarray(img).resize((450, 450), Image.Resampling.BICUBIC), (left, 142))
        layer = section.copy()
        overlay = ImageDraw.Draw(layer)
        for line in cut(candidates[i], z):
            coords = (line-xy[0, 0, :2])*2.5
            overlay.line(tuple(coords.ravel()), fill=ACCENT, width=2)
        canvas.paste(layer, (left, 606))
    displacement = np.linalg.norm(candidates[1][4, 4] - candidates[2][4, 4]) * 7.91
    text(pen, (24, 868), f"No reference at the gap. The two proposals differ by {displacement:.2f} microns.   /   Vesuvius Challenge, CC BY-NC 4.0; modified views.", 17, MUTED)
    out.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--out", type=Path, default=Path("results/figures/existing.png"))
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    render(args.cache, args.out, args.fetch)
