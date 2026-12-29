"""Convert one TIFXYZ sheet to a sparse NGFF/Zarr v2 surface mask on CPU."""
import argparse
import json
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory
import zlib

from surfaces import HERE, SAMPLES, load, source, wire

EDGE = 32
BLOCK = EDGE**3
PRESENT = bytes((i & 1) for i in range(256))
UNCERTAIN = bytes(int((i & 3) == 2) for i in range(256))
REFERENCE = bytes((i >> 2) & 1 for i in range(256))


def blocks(path):
    """Iterate internal chunk dumps as (block_x,block_y,block_z), raw flag bytes."""
    with path.open("rb") as f:
        while header := f.read(12):
            payload = f.read(BLOCK)
            if len(payload) != BLOCK:
                raise ValueError("Truncated block dump")
            yield struct.unpack("<iii", header), payload


def run(mesh, shape_zyx, *, level=0, depth=26, rate=0, window=None,
        global_reference=True, dump=None, checked=False):
    """Window = [first column, first row, excluded column, excluded row] of cells."""
    w, h, _ = mesh
    if window is None:
        window = (0, 0, w-1, h-1)
    if len(shape_zyx) != 3 or min(shape_zyx) < 1 or not 0 <= level <= 12:
        raise ValueError("Expected positive ZYX volume shape and level 0..12")
    shape = [(n + (1 << level)-1) >> level for n in shape_zyx]
    worker = HERE / ".build" / ("checked" if checked else "cover")
    if not worker.is_file():
        raise FileNotFoundError("Build cover.cpp first with make")
    args = [*reversed(shape), level, depth, rate, *window, int(global_reference), dump or "-"]
    result = subprocess.run([worker, *map(str, args)], input=wire(mesh), capture_output=True)
    if result.returncode:
        raise RuntimeError(result.stderr.decode() or f"Worker failed: {result.returncode}")
    return dict(json.loads(result.stdout), level=level, shape_zyx=shape,
                window=list(window), rate=rate, depth=depth, global_reference=global_reference)


def metadata(folder, shape, spacing, name):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / ".zgroup").write_text('{"zarr_format":2}\n')
    axes = [{"name": a, "type": "space", "unit": "micrometer"} for a in "zyx"]
    level = {"path": "0", "coordinateTransformations": [{"type": "scale", "scale": [spacing]*3}]}
    attrs = {"multiscales": [{"version": "0.4", "name": name, "axes": axes, "datasets": [level]}]}
    (folder / ".zattrs").write_text(json.dumps(attrs) + "\n")
    (folder / "0").mkdir()
    config = {"zarr_format": 2, "shape": shape, "chunks": [EDGE]*3, "dtype": "|u1",
              "compressor": {"id": "zlib", "level": 2}, "fill_value": 0, "order": "C",
              "filters": None, "dimension_separator": "."}
    (folder / "0/.zarray").write_text(json.dumps(config) + "\n")


def export(path, dump, result, micrometers):
    """Only definite hits enter the primary mask. Unresolved boxes are separate."""
    root = Path(path)
    if not 0 < micrometers < 10000:
        raise ValueError("Physical spacing must be positive and finite")
    spacing = micrometers * (1 << result["level"])
    streams = [(root, PRESENT, "covered"), (root / "uncertain", UNCERTAIN, "uncertain")]
    if result["rate"]:
        streams.append((root / "uniform", REFERENCE, "uniform"))
    root.mkdir(exist_ok=False)
    for folder, _, name in streams:
        metadata(folder, result["shape_zyx"], spacing, name)
    for (x, y, z), raw in blocks(dump):
        for folder, table, _ in streams:
            data = raw.translate(table)
            if 1 in data:
                (folder / "0" / f"{z}.{y}.{x}").write_bytes(zlib.compress(data, 2))
    (root / "report.json").write_text(json.dumps(result, indent=2) + "\n")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--sample", choices=list(SAMPLES))
    group.add_argument("--mesh", type=Path, help="local TIFXYZ directory")
    cli.add_argument("--shape", type=int, nargs=3, metavar=("Z", "Y", "X"),
                     help="native volume extent for local meshes")
    cli.add_argument("--micrometers", type=float, help="native isotropic voxel pitch for a local mesh")
    cli.add_argument("--window", type=int, nargs=4, metavar=("U0", "V0", "U1", "V1"),
                     help="half-open rectangle of stored-grid cells")
    cli.add_argument("--level", type=int, default=0, help="divide native XYZ by 2^level")
    cli.add_argument("--depth", type=int, default=26, help="subdivision limit (0 to 28)")
    cli.add_argument("--compare", type=int, default=0, metavar="RATE",
                     help="add uniform baseline at RATE samples per voxel; use 4 for quarter voxel")
    cli.add_argument("--local-reference", action="store_true",
                     help="use longest edge within window for the baseline, instead of the whole mesh")
    cli.add_argument("--output", type=Path, help="new, non-existing Zarr group; omit for counts")
    a = cli.parse_args()
    if a.sample:
        if a.shape or a.micrometers is not None:
            cli.error("--sample uses its pinned native dimensions and spacing")
        path = source(a.sample)
        shape = SAMPLES[a.sample]["shape_zyx"]
        spacing = SAMPLES[a.sample]["micrometers"]
    else:
        if not a.shape or (a.output and a.micrometers is None):
            cli.error("--mesh needs --shape; exporting also needs --micrometers")
        path, shape, spacing = a.mesh, a.shape, a.micrometers
    if a.output and a.output.exists():
        cli.error("refusing to overwrite existing output")
    with TemporaryDirectory(dir=HERE / ".build") as temp:
        dump = Path(temp) / "flags" if a.output else None
        answer = run(load(path), shape, level=a.level, depth=a.depth, rate=a.compare,
                     window=a.window, global_reference=not a.local_reference, dump=dump)
        answer["input"] = a.sample or path.name
        if a.output:
            export(a.output, dump, answer, spacing)
        print(json.dumps(answer))


if __name__ == "__main__":
    main()
