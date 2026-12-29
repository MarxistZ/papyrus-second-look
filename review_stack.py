"""Make a self-contained local XY viewer from a review proposal and native CT."""
import argparse
from base64 import b64encode
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile
import zarr

from inspect_gap import ROOT, process
from ct import Crop, SHAPE, jobs
from download import SCANS, digest, fetch_all, folder, mesh_jobs
from mesh import write
from sampling import load_triplet, sample
from solver import estimate
from surfaces import load
from voxelize import blocks, run

SIZE = (17, 256, 256)


def bounds(shape, xyz):
    shape, center = np.array(shape), np.array(xyz[::-1])
    if (shape.shape != (3,) or center.shape != (3,) or np.any(shape < SIZE)
            or np.any(center < 0) or np.any(center >= shape)):
        raise ValueError("Choose a voxel within a scan at least 17 × 256 × 256")
    origin = np.clip(center - np.array(SIZE)//2, 0, shape-SIZE)
    return tuple(slice(int(a), int(a+b)) for a, b in zip(origin, SIZE))


def candidate(review):
    report = json.loads((review/"review.json").read_text())
    if report["status"] != "REVIEW" or not report.get("written"):
        raise ValueError("A held proposal cannot be displayed as a repair")
    mesh = review/"review.tifxyz"
    note = json.loads((mesh/"meta.json").read_text())["wrapfill"]
    if any(note[k] != report[k] for k in ("input_xyz_sha256", "box_rc_hw", "sites", "shape_zyx", "status")):
        raise ValueError("Mismatched review files")
    if note["cross_any"] or note["hold"]:
        raise ValueError("Unexpected veto")
    r, c, h, w = note["box_rc_hw"]
    points = np.array(note["changed_rc_in_box"], dtype=int)
    if (points.shape != (note["sites"], 2) or np.any(points < 0)
            or np.any(points >= (h, w)) or not len(points)):
        raise ValueError("Invalid edit coordinates")
    i, j = points[np.argmin(np.sum((points - [(h-1)/2, (w-1)/2])**2, axis=1))]
    xyz = [round(float(tifffile.imread(mesh/f"{d}.tif", maxworkers=1)[r+i, c+j])) for d in "xyz"]
    return report, xyz


def mask_block(review, report, region):
    group = zarr.open_group(str(review/"changes.zarr"), mode="r")
    a = group["0"]
    scale = group.attrs["multiscales"][0]
    if (list(a.shape) != report["shape_zyx"] or a.dtype != np.uint8
            or [x["name"] for x in scale["axes"]] != list("zyx")
            or scale["datasets"][0]["coordinateTransformations"][0]["scale"] != [report["voxel_um"]]*3):
        raise ValueError("Unexpected mask shape, axes or spacing")
    data = a[region]
    if data.shape != SIZE or np.any(data > 15) or not (data & 2).any():
        raise ValueError("No valid proposed mask in this window")
    return data


def render(dest, report, region, raw, flags, demo=False):
    if (raw.dtype != np.uint8 or flags.dtype != np.uint8 or raw.shape != SIZE
            or flags.shape != SIZE or not np.isfinite(report["voxel_um"]) or report["voxel_um"] <= 0):
        raise ValueError("Expected matching native uint8 blocks with a positive pitch")
    lo, hi = np.percentile(raw, (1, 99))
    if hi-lo < 8:
        lo, hi = 0, 255
    obj = {
        "size": SIZE, "origin": [s.start for s in region],
        "pitch": report["voxel_um"], "box": report["box_rc_hw"], "sites": report["sites"],
        "demo": demo, "lo": int(lo), "hi": int(hi),
        "input": report["input_xyz_sha256"][0],
        "voxels": b64encode(raw.tobytes()).decode("ascii"),
        "flags": b64encode(flags.tobytes()).decode("ascii"),
        "data_id": sha256(raw.tobytes()+flags.tobytes()).hexdigest(),
    }
    source = (ROOT/"stack.html").read_text()
    assert source.count("@@STACK@@") == 1
    payload = json.dumps(obj, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    with dest.open("x", encoding="utf-8") as f:
        f.write(source.replace("@@STACK@@", payload))
    print("ZYX origin:", obj["origin"], "shape:", SIZE, "data SHA-256:", obj["data_id"])
    print("Total nonzero CT voxels:", np.count_nonzero(raw), "witnesses on proposal:", np.count_nonzero(flags&2))


def local(review, ct, center, out):
    report, suggested = candidate(review)
    if ct is None or not ct.is_dir():
        raise ValueError("Supply the native local Zarr ARRAY directory (usually ...zarr/0)")
    volume = zarr.open_array(str(ct), mode="r")
    if list(volume.shape) != report["shape_zyx"] or volume.dtype != np.uint8:
        raise ValueError("CT must be native ZYX uint8 with the same shape as --shape-zyx")
    region = bounds(volume.shape, center if center is not None else suggested)
    render(out, report, region, volume[region], mask_block(review, report, region))


def comparison(mesh, path, shape, region, window):
    """Small comparison ROI from the same coverage kernel for the fixed example."""
    result = run(load(mesh), shape, window=window, depth=28, dump=path)
    if result["uncertain"]:
        raise ValueError("Comparison contains unresolved cells")
    output = np.zeros(SIZE, np.uint8)
    for key, data in blocks(path):
        inside, outside = [], []
        for j, s in zip(reversed(key), region):
            lo, hi = max(j*32, s.start), min(j*32 + 32, s.stop)
            if hi <= lo:
                break
            inside.append(slice(lo-j*32, hi-j*32))
            outside.append(slice(lo-s.start, hi-s.start))
        else:
            tile = np.frombuffer(data, np.uint8).reshape((32,)*3)
            output[tuple(outside)] = tile[tuple(inside)] & 1
    return output


def example(cache, fetch, out):
    # First scheduled square. Region fixed in native voxels before any CT contrast adjustment.
    scroll, turn = "PHerc0139", 26
    shape = SHAPE[scroll]
    region = bounds(shape, (2714, 2660, 2381))
    keys = set(product(*(range(s.start//128, (s.stop-1)//128+1) for s in region)))
    paths = [folder(cache, scroll, w) for w in (25, 26, 27)]
    requests = [job for job in mesh_jobs(cache, "test") if job[1].parent in paths]
    requests.extend(jobs(cache, scroll, keys))
    if fetch:
        fetch_all(requests, cache)
    pinned = json.loads((ROOT/"repair/sha256.json").read_text())
    for key, path, _ in requests:
        if digest(path) != pinned[key]:
            raise ValueError(f"Unexpected object: {key}")
    original, step, guides = load_triplet(cache, scroll, turn)
    case = next(sample(original, step, scroll, turn))
    h, w = case.missing.shape
    assert (case.row, case.col, h, w) == (27, 98, 31, 31)
    with TemporaryDirectory() as td:
        work = Path(td)
        masked = work/"masked.tifxyz"
        study = work/"proposed"
        damaged = original.copy()
        box = (case.row, case.col, h, w)
        sel = np.s_[case.row:case.row+h, case.col:case.col+w]
        damaged[sel] = case.source
        write(masked, damaged, [1/step]*2)
        process(masked, paths[0], paths[2], box, shape, SCANS[scroll]["pitch_um"], study)
        report, _ = candidate(study)
        bits = mask_block(study, report, region)
        pred, _ = estimate(case.source, case.missing, step, guides, controls=True)
        for n, axis in enumerate("xyz"):
            actual = tifffile.imread(study/"review.tifxyz"/f"{axis}.tif", maxworkers=1)[sel]
            np.testing.assert_array_equal(actual, pred["guided"][..., n])
        mixed = work/"blend.tifxyz"
        damaged[sel] = .5*(pred["elastic"] + pred["mid_elastic"])
        write(mixed, damaged, [1/step]*2)
        for mask, mesh in ((16, paths[1]), (32, mixed)):
            bits |= mask * comparison(mesh, work/f"dump-{mask}", shape, region, report["coverage"]["window_uv"])
        crop = Crop(cache, scroll, keys)
        local_region = tuple(slice(s.start-i*128, s.stop-i*128) for s, i in zip(region, crop.offset))
        raw = crop.volume[local_region]
        if not np.all([(bits & flag).any() for flag in (2, 16, 32)]):
            raise ValueError("Missing comparison layer")
        render(out, report, region, raw, bits, demo=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--review", type=Path, help="Output directory from inspect_gap.py")
    mode.add_argument("--example", action="store_true", help="First held-out square on PHerc0139")
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument("--fetch", action="store_true", help="Download pinned example inputs")
    p.add_argument("--ct", type=Path, help="Local native ZYX uint8 Zarr array for --review")
    p.add_argument("--xyz", type=int, nargs=3, help="Native voxel XYZ to center, default near gap center")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.out.exists() or a.out.is_symlink() or a.out.suffix.lower() != ".html":
        p.error("Choose a new .html file")
    if a.example:
        if a.ct or a.xyz is not None:
            p.error("Example uses a fixed CT and location")
        example(a.cache, a.fetch, a.out)
    else:
        if a.fetch or not a.ct or any(p.resolve() in a.out.resolve().parents for p in (a.ct, a.review)):
            p.error("Choose local --ct and an output outside the input folders; --fetch only works on the example")
        local(a.review, a.ct, a.xyz, a.out)


if __name__ == "__main__":
    main()
