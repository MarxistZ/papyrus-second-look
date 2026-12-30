"""Plot registered CT only. No interpolation over missing CT or hidden reference."""
from __future__ import annotations

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi

from ct import LEVEL, grid, needed
from download import SCANS
from figures import BG, INK, MUTED, TEAL, RUST, grey
from sections import cut
from solver import dot, normals

AMBER, CYAN = "#ffc158", "#38edd5"
PAPER, RULE = "#fbfbf8", "#bdcbc9"
WIDTH, TILE, LEFT = 1536, 480, 28


def label(pen, x, y, msg, size=18, colour=INK, anchor="lt"):
    pen.text((x, y), msg, fill=colour, anchor=anchor, font=ImageFont.load_default(size=size))


def texture(xyz, uv, sample):
    """Bilinear chart interpolation for a consistent before/after display."""
    pos = np.stack([ndi.map_coordinates(p, uv, order=1) for p in xyz.transpose(2, 0, 1)], axis=-1)
    return sample(pos)


def transects(m, panel):
    """Choose cuts from the opening alone, independently of CT brightness."""
    h, w = m.shape
    rows, cols = (h-1)*8+1, (w-1)*8+1
    if panel:
        for j in (5, 10, 15):
            yield f"Across the edge at column {j}", np.arange(rows), np.full(rows, j*8)
    else:
        sites = np.argwhere(m)
        r, c = sites[np.argmin(np.linalg.norm(sites-sites.mean(axis=0), axis=-1))]
        yield f"Along local row {r}", np.full(cols, r*8), np.arange(cols)
        yield f"Along local column {c}", np.arange(rows), np.full(rows, c*8)
        k = np.arange(-min(r, c)*8, min(h-1-r, w-1-c)*8+1)
        yield "Diagonal through the opening", k + r*8, k + c*8


def cross_sections(base, flow, missing, panel, sample):
    # Hold locations and normals fixed for *both* comparisons. Positive depth
    # follows the same normal as the one used in the correction.
    xyz, uv = grid(base, 8)
    n = normals(xyz)
    off = dot(flow - base, n[::8, ::8])
    depths = np.linspace(-6, 6, 97, dtype=np.float32)
    cuts = []
    for title, r, c in transects(missing, panel):
        rays = xyz[r, c] + depths[:, None, None]*n[r, c]
        raw = sample(rays)
        sites = (r[::8]//8, c[::8]//8)
        cuts.append((title, raw, missing[sites], off[sites]))
    return uv, cuts


def render(trial, crop, dest):
    """A single page with identical CT frames before and after overlay."""
    w = trial.window
    row = trial.record
    if not row["guide_ct_pass"] or row["original_hold"] or row["local_hold"]:
        raise ValueError("Expected a signal-supported diagnostic after the guide checks")
    factor = 2**LEVEL[w.scroll]
    pitch = SCANS[w.scroll]["pitch_um"]*factor
    base, flow = [trial.surfaces[s]/factor for s in ("original", "local")]
    m = trial.mask
    uv, cuts = cross_sections(base, flow, m, w.panel, crop.sample)
    images = [texture(x, uv, crop.sample) for x in (base, flow)]
    # The known-only view uses exactly the original vertices where covered:
    # all vertices with nonzero bilinear weight must be measured.
    valid = ndi.map_coordinates((~m).astype(float), uv, order=1) > .999999
    if not np.array_equal(images[0][valid], images[1][valid]):
        raise ValueError("Measured texture changed")
    levels = np.percentile(images, [1, 99])
    tiles = [grey(x, levels) for x in images]
    known = np.array(tiles[0])
    known[~valid] = (42, 68, 78)
    tiles.insert(0, Image.fromarray(known))
    height = round(TILE*(w.height-1)/(w.width-1))
    top, cut_height = 153, 182
    start = top + height + 125
    foot = start + cut_height*2 + 46
    image = Image.new("RGB", (WIDTH, foot + 152), BG)
    pen = ImageDraw.Draw(image)
    kind = "Chart ending" if w.panel else "Enclosed gap"
    label(pen, LEFT, 20, f"{w.scroll}  /  w{w.turn:03}  /  {kind}", 32)
    held = bool(row["target_hold"])
    label(pen, WIDTH-LEFT, 26, "HOLD  /  SAME-CHART CROSSING" if held else "HUMAN REVIEW ONLY",
          21, RUST if held else TEAL, "rt")
    header = (f"Native grid origin ({w.row}, {w.col})   /   {w.direction}, stride {w.stride}   /   "
              f"{m.size-w.sites} measured, {w.sites} absent   /   CT level {LEVEL[w.scroll]}   /   "
              f"{pitch:.3f} microns per CT voxel   /   w{w.turn-1:03} and w{w.turn+1:03} guides")
    label(pen, LEFT, 67, header, 19, MUTED)
    pen.line((LEFT, 100, WIDTH-LEFT, 100), fill=RULE, width=2)
    x0 = [LEFT+i*(TILE+20) for i in range(3)]
    titles = ("Published chart", "Geometry", "Locked CT half-step")
    for x, title, tile in zip(x0, titles, tiles, strict=True):
        label(pen, x, top-35, title, 23, TEAL if title == titles[-1] else INK)
        patch = tile.resize((TILE, height), Image.Resampling.BILINEAR)
        image.paste(patch, (x, top))
    label(pen, LEFT, top+height+14,
          "Surface CT at depth 0. Blue-grey: no measured interpolant. Identical contrast for all three views.",
          18, MUTED)
    pen.line((LEFT, top+height+46, WIDTH-LEFT, top+height+46), fill=RULE, width=2)
    label(pen, LEFT, top+height+62, "CT profiles through the geometric surface", 23)
    label(pen, WIDTH-LEFT, top+height+66, "Depth: -6 to +6 CT voxels, positive down. Horizontal units: chart steps.",
          17, MUTED, "rt")
    limits = np.percentile(np.concatenate([p.ravel() for _, p, _, _ in cuts]), [1, 99])
    for x, (title, raw, unknown, change) in zip(x0, cuts, strict=True):
        label(pen, x, start-26, title, 19, MUTED)
        # Put the end samples at the plotting endpoints, not half a pixel out.
        jj, ii = np.mgrid[0:cut_height, 0:TILE]
        img = ndi.map_coordinates(raw, [jj*(len(raw)-1)/(cut_height-1),
                                         ii*(raw.shape[1]-1)/(TILE-1)], order=1)
        tile = grey(img, limits)
        image.paste(tile, (x, start))
        lower = start + cut_height + 8
        image.paste(tile, (x, lower))
        for j, (absent, shift) in enumerate(zip(unknown, change, strict=True)):
            a = x + j*(TILE-1)/(len(unknown)-1)
            b = lower + (cut_height-1)/2
            if absent:
                pen.rectangle((a-4, b-4, a+4, b+4), fill=AMBER, outline=INK)
                b += float(shift)*(cut_height-1)/12
                pen.ellipse((a-5, b-5, a+5, b+5), outline=CYAN, width=3)
            else:
                pen.ellipse((a-4, b-4, a+4, b+4), fill=PAPER, outline=INK)
        label(pen, x, lower+cut_height+10, "0", 16, MUTED)
        label(pen, x+TILE, lower+cut_height+10, str(len(unknown)-1), 16, MUTED, "rt")
    pen.rectangle((LEFT, foot, WIDTH-LEFT, foot+41), fill=INK)
    label(pen, LEFT+16, foot+11, "White: measured", 18, PAPER)
    label(pen, LEFT+213, foot+11, "Gold square: geometry", 18, AMBER)
    label(pen, LEFT+468, foot+11, "Turquoise ring: CT step", 18, CYAN)
    label(pen, WIDTH-LEFT-16, foot+11,
          f"Displacement: mean {row['actual_mean_um']:.2f}, max {row['actual_max_um']:.2f} microns",
          18, PAPER, "rt")
    note = "The same scan informed the fit. No reference exists at the absent sites."
    if held:
        note = (f"HOLD: {row['original_target_cross_any']} geometry and {row['local_target_cross_any']} "
                f"corrected quads intersect the published chart. " + note)
    label(pen, LEFT, foot+60, note, 18, RUST if held else INK)
    label(pen, LEFT, foot+102,
          "Vesuvius Challenge  /  CC BY-NC 4.0  /  scrollprize.org/data  /  Resampled and annotated CT. Sheet identity remains uncertain.",
          17, MUTED)
    image.save(dest)


def intersections(a, b):
    """Strict intersections between line segments in one XY section."""
    def cross(u, v):
        return u[..., 0]*v[..., 1] - u[..., 1]*v[..., 0]

    left = a[:, None, 0]
    v, w = a[:, None, 1]-left, b[:, 1]-b[:, 0]
    delta = b[:, 0] - left
    denom = cross(v, w)
    div = np.where(abs(denom) > 1e-9, denom, 1.)
    t, u = cross(delta, w)/div, cross(delta, v)/div
    good = (abs(denom) > 1e-9) & (t > 0) & (t < 1) & (u > 0) & (u < 1)
    return (left + t[..., None]*v)[good]


def collision_plate(trial, raw, pairs, inputs, crop_class, dest):
    """Select three actual XY sections through a detected, held collision."""
    w, record = trial.window, trial.record
    if not w.panel or not record["target_hold"] or not pairs:
        raise ValueError("Expected an intersecting panel")
    factor = 2**LEVEL[w.scroll]
    pitch = factor*SCANS[w.scroll]["pitch_um"]
    base, flow = [trial.surfaces[s].astype(float)/factor for s in ("original", "local")]
    rr, cc = [np.array([p["published_"+k] for p in pairs]) for k in ("row", "col")]
    # Include nearby measured cells for context. All displayed grid vertices
    # come from the chart as published, before the fit.
    known = raw[max(0, rr.min()-8):rr.max()+10, max(0, cc.min()-8):cc.max()+10].astype(float)/factor
    width, height = 64., 32.
    axis = (base[-1] - base[3]).mean(0)[:2]
    axis /= np.linalg.norm(axis)
    rotation = np.array([axis, [-axis[1], axis[0]]])
    h = TILE//2
    yy, xx = np.mgrid[0:h, 0:TILE]
    pixels = np.stack([xx-(TILE-1)/2, yy-(h-1)/2], axis=-1)
    scale = width/TILE
    candidates = []
    available = []
    for z in range(int(np.ceil(base[..., 2].min())), int(base[..., 2].max())+1):
        original = cut(known, z)
        curves = [cut(x, z, trial.mask) for x in (base, flow)]
        hits = [intersections(x, original) for x in curves]
        events = np.concatenate(hits)
        if not len(events):
            continue
        candidates.append(z)
        origin = events.mean(axis=0)
        # Extreme coordinates of the whole rotated section give a conservative
        # coverage check. Never pad a missing CT pixel.
        corner = pixels[::h-1, ::TILE-1] @ rotation * scale + origin
        lo = np.floor(corner.min(axis=(0, 1))).astype(int)
        hi = np.ceil(corner.max(axis=(0, 1))).astype(int)
        y, x = np.mgrid[lo[1]:hi[1]+1, lo[0]:hi[0]+1]
        keys = needed([np.stack((x, y, np.full_like(x, z)), axis=-1)])
        if keys.issubset(inputs.ct[w.scroll]):
            available.append((z, origin, keys, original, curves, hits))
    if len(available) < 3:
        raise ValueError("Fewer than three fully supported crossing sections")
    chosen = [available[i] for i in np.rint(np.linspace(0, len(available)-1, 3)).astype(int)]
    keys = set().union(*(item[2] for item in chosen))
    crop = crop_class(inputs, w.scroll, keys)
    views = [crop.sample(np.dstack((pixels @ rotation * scale + center, np.full(xx.shape, z))))
             for z, center, *_ in chosen]
    limits = np.percentile(views, [1, 99])
    image = Image.new("RGB", (WIDTH, 1118), BG)
    pen = ImageDraw.Draw(image)
    label(pen, LEFT, 19, f"{w.scroll}  /  w{w.turn:03}  /  The extension crosses an existing trace", 31)
    label(pen, WIDTH-LEFT, 26, "HOLD  /  DO NOT MERGE", 21, RUST, "rt")
    label(pen, LEFT, 66, f"Panel origin ({w.row}, {w.col})   /   {w.direction}, stride {w.stride}   /   "
          f"Existing w{w.turn:03} cells hit at columns {cc.min()} to {cc.max()}   /   "
          f"CT level {LEVEL[w.scroll]}   /   {pitch:.3f} microns per voxel", 19, MUTED)
    pen.line((LEFT, 98, WIDTH-LEFT, 98), fill=RULE, width=2)
    header = ["CT without overlays", "Geometry + existing trace", "CT half-step + existing trace"]
    x0 = [LEFT+500*i for i in range(3)]
    for x, title in zip(x0, header, strict=True):
        label(pen, x, 114, title, 22)
    for n, ((z, center, _, original, curves, hits), ct) in enumerate(zip(chosen, views, strict=True)):
        top = 152+n*278
        tile = grey(ct, limits)
        for k, x in enumerate(x0):
            section = tile.copy()
            art = ImageDraw.Draw(section)
            if k == 0:
                length = 100/pitch/scale
                art.line((14, h-17, 14+length, h-17), fill=INK, width=7)
                art.line((14, h-17, 14+length, h-17), fill=PAPER, width=3)
            else:
                def project(data):
                    return (data-center) @ rotation.T / scale + [(TILE-1)/2, (h-1)/2]

                for trace, colour in ((original, AMBER), (curves[k-1], CYAN)):
                    lines = project(trace)
                    for line in lines:
                        art.line(tuple(line.ravel()), fill=INK, width=4)
                    for line in lines:
                        art.line(tuple(line.ravel()), fill=colour, width=2)
                for a, b in project(hits[k-1]):
                    art.ellipse((a-9, b-9, a+9, b+9), outline=INK, width=4)
                    art.ellipse((a-8, b-8, a+8, b+8), outline=PAPER, width=2)
            image.paste(section, (x, top))
            if k == 0:
                caption = f"Z = {z}   /   100 micron bar"
            else:
                count = len(hits[k-1])
                caption = f"{count} crossing{'s' if count != 1 else ''} in this section"
            label(pen, x, top+h+7, caption, 16, MUTED)
    pen.rectangle((LEFT, 983, WIDTH-LEFT, 1025), fill=INK)
    label(pen, LEFT+15, 995, f"Gold: existing w{w.turn:03}", 18, AMBER)
    label(pen, LEFT+238, 995, "Turquoise: proposed extension", 18, CYAN)
    label(pen, LEFT+560, 995, "White rings: crossings", 18, PAPER)
    label(pen, WIDTH-LEFT-16, 995, f"Intersecting quads in 3D: {record['original_target_cross_any']} to "
          f"{record['local_target_cross_any']} of {record['original_quads']}", 18, PAPER, "rt")
    label(pen, LEFT, 1043, "Selected XY sections through detected crossings. Same contrast; rotated in plane. "
          "Neither proposal is safe to merge. The same CT informed the fit.", 17, RUST)
    label(pen, LEFT, 1080, "Vesuvius Challenge  /  CC BY-NC 4.0  /  scrollprize.org/data  /  "
          "Resampled CT with triangle sections. No physical ground truth.", 17, MUTED)
    image.save(dest)
    return dict(case=w.name, crossing_levels=candidates, covered_levels=[x[0] for x in available],
                display_chunks_zyx=[list(k) for k in sorted(keys)], display_width_voxels=width,
                display_height_voxels=height, horizontal_xy=axis.tolist(), contrast=limits.tolist(),
                sections=[dict(z=z, center_xy=center.tolist(), line_crossings=list(map(len, hits)))
                          for z, center, _, _, _, hits in chosen])
