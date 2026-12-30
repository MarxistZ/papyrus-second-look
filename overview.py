"""Make the three-scroll comparison from the first scheduled square per specimen."""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean

from PIL import Image, ImageDraw, ImageFont, PngImagePlugin

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT/"repair/results"
COLS = (("ref", "Released trace", 0), ("mid_elastic", "Elastic midpoint", 3),
        ("half", "50:50 blend", 4), ("guided", "Rim correction", 5))
PAPER, INK, SOFT = "#f7f7f2", "#102e37", "#48626b"
TEAL, RUST = "#00685e", "#a43e11"


def load(name):
    with (RESULTS/(name+".csv")).open(newline="") as f:
        return {(r["case"], r["method"]): r for r in csv.DictReader(f)}


def build():
    data = load("holdout") | load("blend")
    ct = load("ct_test")
    source = json.loads((ROOT/"repair/scans.json").read_text())
    width, side, gap, start = 1528, 300, 16, 248
    out = Image.new("RGB", (width, 1610), PAPER)
    draw = ImageDraw.Draw(out)

    def label(x, y, msg, size, color=INK, *, bold=False):
        font = ImageFont.load_default(size=size)
        draw.text((x, y), msg, font=font, fill=color, stroke_width=int(bold), stroke_fill=color)

    def divider(y):
        draw.line((30, y, width-30, y), fill="#b5c9c6", width=2)

    label(30, 21, "Can the neighbouring turns predict the missing sheet?", 37, bold=True)
    label(30, 76, "540 large gaps  /  mean normal error", 25, SOFT)
    for j, (method, caption, _) in enumerate(COLS):
        at = start + j*(side+gap)
        if method != "ref":
            values = [float(r["mean_normal_um"]) for (_, m), r in data.items()
                      if m == method and r["kind"] in ("square", "strip", "oblique")]
            if len(values) != 540:
                raise ValueError("Incomplete geometry comparison")
            label(at, 70, f"{mean(values):.2f} microns", 30, TEAL if j == 3 else INK, bold=True)
        label(at, 136, caption, 27, TEAL if j == 3 else INK, bold=True)
    divider(120)
    for i, (sc, spec) in enumerate(source.items()):
        turn = spec["test"][0]
        name = f"{sc}_w{turn:03}_000_square"
        record = ct[name, "guided"]
        level = int(record["section_factor"]).bit_length()-1
        top = 185 + i*450
        label(30, top+9, sc, 29, bold=True)
        label(30, top+52, f"Turn {turn:03}", 26)
        label(30, top+118, "Hidden area", 23, SOFT)
        label(30, top+152, "23 by 23 sites", 23)
        label(30, top+231, "Normal error", 22, SOFT)
        label(30, top+267, "in microns", 22, SOFT)
        label(30, top+332, f"XY at Z {record['section_z']}", 22)
        label(30, top+367, f"CT level {level}", 22, SOFT)
        with Image.open(RESULTS/"figures"/(name+".png")) as image:
            if image.size != (2416, 1028):
                raise ValueError("Regenerate the original plate with repair/figures.py")
            best = min(float(data[name, m]["mean_normal_um"]) for m, _, _ in COLS[1:])
            for j, (m, _, col) in enumerate(COLS):
                x, x0 = start+j*(side+gap), 28+col*396
                # Keep both complete tiles and their common contrast.
                for src, h, dst in ((144, 380, top), (576, 152, top+310)):
                    tile = image.crop((x0, src, x0+380, src+h))
                    out.paste(tile.resize((side, round(h*side/380)), Image.Resampling.LANCZOS), (x, dst))
                if m == "ref":
                    continue
                val = float(data[name, m]["mean_normal_um"])
                color = TEAL if val == best else (RUST if j == 3 else INK)
                draw.rectangle((x+209, top+266, x+299, top+299), fill=color)
                label(x+224, top+269, f"{val:.2f}", 23, "white", bold=val == best)
        divider(top+439)
    label(30, 1538, "First square per scroll   /   Surface bar: 1 mm   /   XY: cyan = displayed surface, gold = hidden trace", 23)
    label(30, 1575, "Vesuvius Challenge   /   CC BY-NC 4.0   /   CT and meshes cropped, resampled and annotated. See repair/DATA.md.", 19, SOFT)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Create a new PNG; omit to verify published pixels")
    args = parser.parse_args()
    image = build()
    if args.out:
        meta = PngImagePlugin.PngInfo()
        meta.add_itxt("Source", "https://scrollprize.org/data · CT Scans of Herculaneum Papyri")
        meta.add_itxt("License", "https://creativecommons.org/licenses/by-nc/4.0/")
        meta.add_itxt("Attribution", (ROOT/"repair/DATA.md").read_text().split("**Dataset citation:** ")[1].split("\n")[0])
        with args.out.open("xb") as f:
            image.save(f, format="PNG", pnginfo=meta)
    else:
        with Image.open(ROOT/"overview.png") as saved:
            if saved.size != image.size or saved.tobytes() != image.tobytes():
                raise ValueError("Overview pixels changed")
        print("Three first squares and all 540 aggregate inputs checked.")
