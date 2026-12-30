"""Reconstruct an open edge, read it back and inspect against a concealed trace."""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np
import tifffile
import zarr

from inspect_gap import ROOT, process
from review_stack import bounds, comparison, mask_block, render, candidate
from benchmark import scores
from ct import SHAPE, Crop, jobs
from download import folder, SCANS
from fresh_data import acquire, mesh_files
from fresh_test import locations, requirements
from mesh import write
from profile_flow import locked
from repair import fingerprint
from sampling import load_triplet
from solver import estimate, normals

SC = "PHerc0139"
TURN = 39
SHAPE0 = SHAPE[SC]
BOX = (0, 0, 12, 21)
REGION = bounds(SHAPE0, (3624, 4560, 7479))


def inputs(cache, fetch):
    paths = [folder(cache, SC, n) for n in (38, 39, 40)]
    meshes = {key for key, path, _ in mesh_files(cache) if path.parent in paths}
    if len(meshes) != 12:
        raise ValueError("Incomplete mesh plan")
    acquire(cache, "mesh", fetch=fetch, subset=meshes)
    target, step, guides = load_triplet(cache, SC, TURN)
    case = next(c for c in locations(target, SC, TURN, step) if c.kind == "top")
    if (case.row, case.col, case.index) != (373, 184, 0):
        raise ValueError("Seeded example changed")
    base = estimate(case.source, case.missing, step, guides)[0]["guided"]
    scan = requirements(SC, base)
    keys = {k for k, _, _ in jobs(cache, SC, scan)}
    acquire(cache, "scan", fetch=fetch, subset=keys)
    # The display starts at the centre of the geometry-only proposal.
    # These five additional objects are never read by the estimator.
    display = set(product(*(range(s.start//128, (s.stop-1)//128+1) for s in REGION)))
    extras = acquire(cache, "scan", fetch=fetch, directory=ROOT/"scanfit/edge")
    if set(extras) != {k for k, _, _ in jobs(cache, SC, display-scan)} or len(scan) != 16:
        raise ValueError("Unexpected scan plan")
    return paths, case, base, scan, display


def partial_array(cache, directory, keys):
    """Only a small part of this array exists; never interpret it as a complete CT."""
    directory.mkdir()
    spec = dict(zarr_format=2, chunks=[128]*3, shape=SHAPE0, order="C",
                dtype="|u1", filters=None, compressor=None, fill_value=0, dimension_separator="/")
    (directory/".zarray").write_text(json.dumps(spec) + "\n")
    (directory/".zattrs").write_text(json.dumps({
        "_ARRAY_DIMENSIONS": ["z", "y", "x"], "partial": True,
        "scope": "Only the listed chunks exist. Never use missing chunks as observations.",
        "available": sorted(keys), "source": SCANS[SC]["ct"]+"0/",
    }) + "\n")
    for _, source, _ in jobs(cache, SC, keys):
        dest = directory/source.relative_to(cache/"ct"/SC/"0")
        dest.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(source, dest)


def check_saved(directory, case, expected, method):
    report, _ = candidate(directory)
    if report["priority"]["status"] != "UNRANKED" or report["cross_any"] or report["hold"]:
        raise ValueError("Unexpected priority or veto")
    xyz = np.stack([tifffile.imread(directory/"review.tifxyz"/f"{k}.tif") for k in "xyz"], axis=-1)
    np.testing.assert_array_equal(xyz.view("u4"), expected.view("u4"))
    np.testing.assert_array_equal(xyz[~case.missing].view("u4"), case.source[~case.missing].view("u4"))
    if fingerprint(xyz) != report["output_xyz_sha256"]:
        raise ValueError("Wrong chart")
    metrics = scores(case, method, xyz)
    normal = normals(case.xyz.astype(float))
    error = abs(np.sum((xyz - case.xyz.astype(float)) * normal, axis=-1))*SCANS[SC]["pitch_um"]
    by_row = error[4:].mean(axis=1)
    return report, {"normal_um": float(metrics["mean_normal_um"]),
                    "xyz_um": float(metrics["mean_xyz_um"]),
                    "row_um": np.round(by_row, 3).tolist(), "over50": metrics["over50"]}


def demo(cache, dest, fetch=False):
    cache, dest = Path(cache).resolve(), Path(dest)
    if (dest.exists() or dest.is_symlink() or not dest.parent.is_dir()
            or cache in dest.resolve().parents or dest.resolve() in (cache, *cache.parents)):
        raise ValueError("Use a new output folder separate from the cache")
    paths, case, base, scan, display = inputs(cache, fetch)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        root = Path(tmp)
        work = root / "example"
        work.mkdir()
        vol = work/"partial.zarr"
        partial_array(cache, vol, scan | display)
        source = work/"masked.tifxyz"
        write(source, case.source, [1/case.step]*2)
        pitch = SCANS[SC]["pitch_um"]
        dirs = [work/"geometry", work/"refined"]
        for dst, ct in zip(dirs, (None, vol)):
            run = process(source, paths[0], paths[2], BOX, SHAPE0, pitch, dst,
                          panel=True, ct=ct)
            if run["status"] != "REVIEW":
                raise ValueError("Example held; inspect the result before use")
        # The reference contributes only to scoring and display, after both exports.
        update, _ = locked(base, case.missing, Crop(cache, SC, scan).sample, 1)
        first, initial = check_saved(dirs[0], case, base, "guided")
        final, corrected = check_saved(dirs[1], case, update, "flow")
        if (first["input_xyz_sha256"] != final["input_xyz_sha256"]
                or final["ct"]["ct_chunks"] != len(scan)
                or abs(initial["normal_um"] - 28.4612) > .1
                or abs(corrected["normal_um"] - 19.0068) > .1):
            raise ValueError("Readback or CT fit differs from the trial")
        reference = root/"reference.tifxyz"
        write(reference, case.xyz, [1/case.step]*2)
        flags = mask_block(dirs[1], final, REGION)
        old = mask_block(dirs[0], first, REGION)
        if np.any((old | flags) & 12):
            raise ValueError("Unresolved comparison mask")
        flags |= 32 * ((old & 2) != 0).astype(np.uint8)
        flags |= 16 * comparison(reference, root/"ref", SHAPE0, REGION, final["coverage"]["window_uv"])
        data = zarr.open_array(str(vol), mode="r")[REGION]
        crop = Crop(cache, SC, display)
        sl = tuple(slice(s.start-128*i, s.stop-128*i) for s, i in zip(REGION, crop.offset))
        np.testing.assert_array_equal(data, crop.volume[sl])
        if not all((flags & k).any(axis=(1, 2)).all() for k in (2, 16, 32)):
            raise ValueError("A section is missing a comparison")
        detail = {"case": case.name, "geometry": initial, "refined": corrected,
                  "measured_rows": 4, "withheld_rows": 8, "sites": final["sites"]}
        (work/"scores.json").write_text(json.dumps(detail, indent=2, allow_nan=False)+"\n")
        render(work/"PHerc0139-w039.html", final, REGION, data, flags, demo=True, edge=detail)
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        work.rename(dest)
    return detail


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("edge-cache"))
    p.add_argument("--out", type=Path, default=Path("edge-example"))
    p.add_argument("--fetch", action="store_true", help="Allow the 49 MB pinned download")
    args = p.parse_args()
    print(json.dumps(demo(args.cache, args.out, args.fetch), indent=2))
