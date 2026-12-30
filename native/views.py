"""After-fit CT check on index 000 of every held-out turn; no replacement cases."""
from __future__ import annotations

import csv
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage

from benchmark import scores, write_csv
from ct import Crop, LEVEL, compare_texture, jobs, needed, profile_grid, region_mask
from download import ROOT, SCANS
from sections import Section

LABELS = {"ref": "Withheld mesh", "villa": "InpaintSurface / Ceres",
          "vc": "VC loss / L-BFGS-B", "guided": "Guided / two flanks"}


def chunks_for_display(case, planes, section):
    # Exact interpolation neighbors for the displayed texture, the masked
    # five-depth profiles and the section; no online fallback or zero padding.
    chunks = needed([section.plane()])
    for surface in planes.values():
        xyz, normal, uv = profile_grid(surface, case.step, case.scroll)
        inside = region_mask(case.missing, uv)
        for d in (-6, -3, 0, 3, 6):
            path = xyz + d * normal
            chunks.update(needed([path[inside] if abs(d) == 6 else path]))
    return chunks


def gray(values, limits):
    lo, hi = limits
    a = np.clip((values-lo) * (255 / max(1., hi-lo)), 0, 255)
    return Image.fromarray(a.astype(np.uint8)).convert("RGB")


def plate(path, case, section, planes, crop, records):
    col, margin, gap = 288, 22, 14
    width = 2*margin + 4*col + 3*gap
    dark, muted, teal = "#122b37", "#425862", "#006961"
    gold, trace = "#ffba56", "#4cf5dc"
    image = Image.new("RGB", (width, 664), "#f6f6f1")
    pen = ImageDraw.Draw(image)

    def text(x, y, label, size=16, color=dark):
        pen.text((x, y), label, font=ImageFont.load_default(size), fill=color)

    pitch = SCANS[case.scroll]["pitch_um"]
    text(margin, 12, f"{case.scroll}   /   w{case.turn:03}   /   square 000", 26)
    text(width-363, 17, f"Row {case.row}   /   column {case.col}   /   stride {case.stride}", 17, muted)
    text(margin, 49, "Surface CT at depths -3, 0, +3 (mean)   /   common contrast   /   "
         "turquoise: hidden 23 x 23 sites   /   bars: 1 mm nominal", 16, muted)
    texture = {}
    for method, plane in planes.items():
        xyz, n, uv = profile_grid(plane, case.step, case.scroll)
        texture[method] = np.mean([crop.sample(xyz + d*n) for d in (-3, 0, 3)], axis=0)
    mask = region_mask(case.missing, uv)
    outline = ndimage.binary_dilation(mask, iterations=2) & ~mask
    contrast = np.percentile(np.stack(list(texture.values())), [1, 99])
    plane = crop.sample(section.plane())
    raw = gray(plane, np.percentile(plane, [.5, 99.5]))
    level = LEVEL[case.scroll]
    text(margin, 407, f"XY   /   L{level}, Z = {section.z}   /   "
         f"{section.width * section.factor * pitch / 1000:.2f} mm across, rotated in plane   /   "
         "turquoise: displayed mesh   /   gold: concealed trace", 16, muted)
    for index, (key, title) in enumerate(LABELS.items()):
        x = margin + index * (col + gap)
        text(x, 80, title, 19, teal if key == "villa" else dark)
        tile = np.array(gray(texture[key], contrast))
        tile[outline] = (76, 245, 220)
        tile = Image.fromarray(tile).resize((col, col), Image.Resampling.LANCZOS)
        bar = round(col * 1000 / (case.step * pitch * (case.xyz.shape[1]-1)))
        stroke = ImageDraw.Draw(tile)
        for color, thick in (("black", 6), ("white", 3)):
            stroke.line((12, col-13, 12+bar, col-13), fill=color, width=thick)
        image.paste(tile, (x, 107))
        overlay = raw.copy()
        layer = ImageDraw.Draw(overlay)
        if key != "ref":
            for seg in section.lines(case.xyz, mask=case.missing):
                layer.line(tuple(seg.ravel()), fill=gold, width=4)
        for seg in section.lines(planes[key]):
            layer.line(tuple(seg.ravel()), fill=trace, width=3)
        image.paste(overlay.resize((col, round(.4*col)), Image.Resampling.LANCZOS), (x, 434))
        if key == "ref":
            text(x, 561, "Error along held-out normal", 16, muted)
            text(x, 584, "CT: five-depth profiles", 16, muted)
        else:
            row = records[key]
            text(x, 561, f"Mean: {row['mean_normal_um']:.2f} um", 16)
            msg = (f"NCC {row['ct_ncc']:.3f}   /   MAE {row['ct_mae']:.2f}"
                   if row["status"] == "ok" else "No reference CT signal")
            text(x, 584, msg, 16, teal if row["status"] == "ok" else "#963914")
    pen.line((margin, 613, width-margin, 613), fill="#c0ceca")
    text(margin, 625, "Vesuvius Challenge and contributors   /   CC BY-NC 4.0   /   Resampled CT and mesh. "
         "MAE in 8-bit levels. Geometry comparison only.", 15, muted)
    image.quantize(colors=256, dither=Image.Dither.NONE).save(path, optimize=True)


def render_all(cache, out, squares, check_objects):
    with (ROOT / "results/ct_test.csv").open(newline="") as stream:
        ref = {(r["case"], r["method"]): r for r in csv.DictReader(stream)
               if r["case"].endswith("_000_square") and r["method"] in ("guided", "vc")}
    if len(squares) != 12 or {(c.name, k) for c, _ in squares for k in ("guided", "vc")} != set(ref):
        raise ValueError("Different CT schedule")
    (out / "figures").mkdir()
    rows = []
    for case, pred in squares:
        section = Section(case)
        planes = {"ref": case.xyz, **pred}
        chunks = chunks_for_display(case, planes, section)
        check_objects(jobs(cache, case.scroll, chunks))
        crop = Crop(cache, case.scroll, chunks)
        records = {}
        for method, plane in pred.items():
            metric = compare_texture(crop, case.xyz, plane, case.missing, case.step)
            expected = ref[case.name, method if method != "villa" else "guided"]
            for field, value in (("section_z", section.z), ("section_factor", section.factor),
                                 ("pixels", metric["pixels"]), ("nonzero_ref_pixels", metric["nonzero_ref_pixels"])):
                if value != int(expected[field]):
                    raise ValueError(f"Different CT sampling: {case.name} {field}")
            signal = metric["nonzero_ref_pixels"] > 0
            if not signal:
                for field in ("ct_mae", "ct_ncc", "ct_ncc_nonzero_ref"):
                    metric[field] = ""
            else:
                for field, tol in (("ct_ncc", .0005), ("ct_ncc_nonzero_ref", .0005), ("ct_mae", .02)):
                    if not np.isfinite(metric[field]) or (method != "villa" and not np.isclose(
                            metric[field], float(expected[field]), atol=tol, rtol=0)):
                        raise ValueError(f"CT score mismatch: {case.name} {method} {field}")
            row = {"case": case.name, "scroll": case.scroll, "method": method,
                   "section_z": section.z, "section_factor": section.factor,
                   "ct_level": LEVEL[case.scroll], "ct_mae_unit": "uint8_level",
                   "ct_voxel_um": section.factor * SCANS[case.scroll]["pitch_um"],
                   "mean_normal_um": scores(case, method, plane)["mean_normal_um"],
                   "status": "ok" if signal else "no_reference_signal", **metric}
            rows.append(row)
            records[method] = row
        plate(out / "figures" / f"{case.name}.png", case, section, planes, crop, records)
        print(case.name, records["villa"]["status"], len(chunks), "verified CT chunks", flush=True)
        del crop
    write_csv(out / "ct.csv", rows)
