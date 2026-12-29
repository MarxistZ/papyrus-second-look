"""Download and verify four public Vesuvius meshes, or read a local TIFXYZ."""
from array import array
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import json
import math
import struct
import sys

from PIL import Image

HERE = Path(__file__).resolve().parent
BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
SAMPLES = json.loads((HERE / "samples.json").read_text())


def fetch(entry):
    name, file = entry
    sample = SAMPLES[name]
    dest = HERE / ".data" / name / file
    expected = sample["sha256"][file]
    if dest.is_file():
        if sha256(dest.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Local file changed: {dest}")
        return
    with urlopen(BUCKET + sample["mesh"] + "/" + file, timeout=30) as response:
        data = response.read(2_000_000)
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected bytes for {name}/{file}; inspect source before updating")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("xb") as stream:
        stream.write(data)


def source(name):
    desc = SAMPLES[name]
    path = HERE / ".data" / name
    for file, digest in desc["sha256"].items():
        if sha256((path / file).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch: {name}/{file}")
    if (path / "mask.tif").exists():
        raise ValueError(f"Unexpected mask on pinned mesh {name}")
    return path


def load(path):
    """Raw float32 data, row-major; restrict input to one grayscale plane per axis."""
    metadata = json.loads((path / "meta.json").read_text())
    if metadata.get("format", "tifxyz") != "tifxyz":
        raise ValueError("Expected a TIFXYZ directory")
    axes = []
    for letter in "xyz":
        with Image.open(path / f"{letter}.tif", formats=["TIFF"]) as im:
            if im.mode != "F" or im.n_frames != 1 or im.width * im.height > 10_000_000:
                raise ValueError("Expected single-plane float32 TIFF, at most 10M grid points")
            if axes and im.size != (w, h):
                raise ValueError("Coordinate planes have different sizes")
            w, h = im.size
            axis = array("f")
            axis.frombytes(im.tobytes("raw", "F;32F"))
            if sys.byteorder == "big":
                axis.byteswap()
            axes.append(axis)
    mask = path / "mask.tif"
    if mask.exists():
        with Image.open(mask, formats=["TIFF"]) as im:
            if im.mode not in ("1", "L", "I;16") or im.width % w or im.height % h:
                raise ValueError("Expected an integer multiple of the grid shape for mask.tif")
            fw, fh = im.width // w, im.height // h
            for y in range(im.height):
                for x in range(im.width):
                    if im.getpixel((x, y)) == 0:
                        axes[0][(y // fh) * w + x // fw] = -1
    return w, h, axes


def wire(mesh):
    w, h, axes = mesh
    if sys.byteorder != "little" or array("f").itemsize != 4:
        raise RuntimeError("Worker protocol requires little-endian binary32")
    if len(axes) != 3 or any(len(a) != w * h for a in axes):
        raise ValueError("Mesh length mismatch")
    return struct.pack("<II", w, h) + b"".join(a.tobytes() for a in axes)


def describe(name):
    w, h, axes = load(source(name))
    pts = list(zip(*axes))
    valid = [all(math.isfinite(x) and x >= 0 for x in p) for p in pts]
    def lengths(delta):
        return sorted(math.dist(pts[i], pts[i + delta])
                      for i in range(len(pts) - delta)
                      if (delta > 1 or (i + 1) % w) and valid[i] and valid[i + delta])
    values = []
    for step in (1, w):
        d = lengths(step)
        values.append(f"{d[len(d)//2]:.2f}/{d[-1]:.2f}")
    print(f"{name} {w}×{h}; {sum(valid)} valid vertices; median/max edge u,v: {values}")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--fetch"]):
        raise SystemExit("usage: python3 -B surfaces.py [--fetch]")
    if "--fetch" in sys.argv:
        tasks = [(k, f) for k, sample in SAMPLES.items() for f in sample["sha256"]]
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(fetch, tasks))
    for sample in SAMPLES:
        describe(sample)
