"""Make a self-contained local XY viewer from a review proposal and native CT."""
import argparse
from base64 import b64encode
import csv
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile
from PIL import Image, ImageDraw

from inspect_gap import ROOT, map_digest, process, report_digest
from local_ct import LocalScan
from crossings import quads
from ct import Crop, SHAPE, jobs
from download import SCANS, digest, fetch_all, folder, mesh_jobs
from mesh import valid, write
from repair import fingerprint, read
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
    if not isinstance(report, dict) or report.get("report_sha256") != report_digest(report):
        raise ValueError("Review record changed or predates integrity checks; rerun inspect_gap.py")
    if (report["status"] != "REVIEW" or report.get("written") is not True
            or report.get("hold") != "" or report.get("cross_any") != 0 or report.get("patch_cross_any") != 0
            or report.get("target_intersections", {}).get("cross_any") != 0):
        raise ValueError("A held proposal cannot be displayed as a repair")
    mesh = review/"review.tifxyz"
    if (mesh.is_symlink() or {f.name for f in mesh.iterdir()} != {"meta.json", "x.tif", "y.tif", "z.tif"}
            or any(f.is_symlink() or not f.is_file() for f in mesh.iterdir())):
        raise ValueError("Unexpected files in proposal")
    raw = (mesh/"meta.json").read_bytes()
    if sha256(raw).hexdigest() != report.get("meta_sha256"):
        raise ValueError("Review metadata changed")
    meta = json.loads(raw)
    note = meta["wrapfill"]
    if (not note.get("output_xyz_sha256") or any(
            k not in report or report[k] != v for k, v in note.items()
            if k not in ("changed_rc_in_box", "previous_xyz"))):
        raise ValueError("Mismatched review files")
    if "ct" in report:
        before = note.get("before_ct", {})
        if (before.get("hold") != "" or before.get("cross_any") != 0 or before.get("patch_cross_any") != 0
                or before.get("target_intersections", {}).get("cross_any") != 0
                or note["ct"].get("status") != "proposed" or not note["ct"].get("actual_max_voxels")):
            raise ValueError("Missing or held original fit")
    if (note["cross_any"] or note.get("patch_cross_any") != 0 or note["hold"] or not note["guided_ok"]
            or not np.allclose(np.asarray(meta["scale"])*report["mesh_step_um"], report["voxel_um"])):
        raise ValueError("Unexpected veto")
    r, c, h, w = note["box_rc_hw"]
    points = np.array(note["changed_rc_in_box"])
    if (points.dtype.kind not in "iu" or points.shape != (note["sites"], 2)
            or np.unique(points, axis=0).shape != points.shape or np.any(points < 0)
            or np.any(points >= (h, w)) or not len(points)):
        raise ValueError("Invalid edit coordinates")
    chart = np.stack([tifffile.imread(mesh/f"{d}.tif", maxworkers=1) for d in "xyz"], axis=-1)
    if (chart.dtype != np.float32 or chart.ndim != 3 or fingerprint(chart) != note["output_xyz_sha256"]
            or min(r, c) < 0 or r+h > chart.shape[0] or c+w > chart.shape[1]):
        raise ValueError("Review chart does not match recorded fit")
    i, j = points[np.argmin(np.sum((points - [(h-1)/2, (w-1)/2])**2, axis=1))]
    xyz = [round(float(v)) for v in chart[r+i, c+j]]
    replacements = r+points[:, 0], c+points[:, 1]
    if note.get("refit"):
        previous = np.asarray(note["previous_xyz"], dtype=np.float32)
        if previous.shape != (len(points), 3) or not valid(previous).all():
            raise ValueError("Invalid prior coordinates")
        chart[replacements] = previous
    else:
        chart[replacements] = -1
    if fingerprint(chart) != note["input_xyz_sha256"][0]:
        raise ValueError("Recorded edit mask cannot restore the measured input")
    return report, xyz


def mask_block(review, report, region):
    try:
        import zarr
    except ImportError as exc:
        raise ValueError("Install zarr==3.1.5 to read change maps") from exc
    path = review/"changes.zarr"
    if (path.is_symlink() or not path.is_dir()
            or map_digest(path) != report["coverage"]["map_sha256"]):
        raise ValueError("Change map is incomplete, altered or from a different fit")
    coverage = report["coverage"]
    for i, which in enumerate(("original", "proposal")):
        for bit, field in ((1 << i, "hit"), (4 << i, "uncertain")):
            if coverage[which][field] != sum(v for k, v in coverage["nonzero_counts"].items() if int(k) & bit):
                raise ValueError("Change map counts disagree with the recorded coverage")
    group = zarr.open_group(str(path), mode="r")
    a = group["0"]
    scale = group.attrs["multiscales"][0]
    if (list(a.shape) != report["shape_zyx"] or a.dtype != np.uint8
            or a.chunks != (32,)*3 or a.fill_value != 0 or scale.get("version") != "0.4"
            or scale["axes"] != [{"name": x, "type": "space", "unit": "micrometer"} for x in "zyx"]
            or scale.get("coordinateTransformations") or len(scale["datasets"]) != 1
            or scale["datasets"][0]["path"] != "0"
            or len(scale["datasets"][0]["coordinateTransformations"]) != 1
            or scale["datasets"][0]["coordinateTransformations"][0]["type"] != "scale"
            or scale["datasets"][0]["coordinateTransformations"][0]["scale"] != [report["voxel_um"]]*3):
        raise ValueError("Unexpected mask shape, axes or spacing")
    data = a[region]
    if data.shape != SIZE or np.any(data > 15) or not (data & 2).any():
        raise ValueError("No valid proposed mask in this window")
    return data


def guide_sections(guides, report, region):
    """Rasterize the actual measured guide triangles at each native Z.

    The display uses the NW–SE split and never changes the coverage map or
    any veto. A shared display pixel is insufficient to infer an intersection.
    """
    marks = np.zeros(SIZE, dtype=np.uint8)
    low = np.array([s.start for s in region[::-1]], dtype=float)
    high = np.array([s.stop for s in region[::-1]], dtype=float)
    for i, (path, expected) in enumerate(zip(guides, report["input_xyz_sha256"][1:], strict=True)):
        xyz, meta = read(path)
        if (fingerprint(xyz) != expected or not np.allclose(
                np.asarray(meta["scale"])*report["mesh_step_um"], report["voxel_um"], rtol=1e-5, atol=0)):
            raise ValueError("Use both measured guides from the fit in the same order")
        faces = quads(xyz, bounds=(low-1, high))
        if len(faces) > 100_000:
            raise ValueError("Too many guide faces in this crop")
        triangles = np.vstack([faces[:, [0, 1, 2]], faces[:, [0, 2, 3]]]).astype(float) - low
        for z in range(SIZE[0]):
            a = triangles[(triangles[..., 2].min(1) <= z) & (triangles[..., 2].max(1) > z)]
            b = np.roll(a, -1, axis=1)
            selected = (a[..., 2] > z) != (b[..., 2] > z)
            a, b = a[selected], b[selected]
            t = (z-a[:, 2])/(b[:, 2]-a[:, 2])
            lines = a[:, :2] + t[:, None]*(b[:, :2]-a[:, :2])
            if not np.isfinite(lines).all() or np.any(abs(lines) > 1_000_000):
                raise ValueError("Guide section exceeds supported extent")
            image = Image.new("L", SIZE[:0:-1])
            draw = ImageDraw.Draw(image)
            for line in np.floor(lines+.5).astype(int).reshape(-1, 4):
                draw.line(line.tolist(), fill=64 << i)
            marks[z] |= np.asarray(image)
    return marks


def render(dest, report, region, raw, flags, demo=False, edge=None, conflict=None, opening=None, failure=None):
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
    if edge:
        obj["edge"] = edge
    if conflict:
        obj["conflict"] = conflict
    if opening:
        obj["opening"] = opening
    if failure:
        obj["failure"] = failure
    if np.any(flags & 192):
        obj["guides"] = report["input_xyz_sha256"][1:]
    if not demo:
        obj["output"] = report["output_xyz_sha256"]
        obj["target"] = report["target_xyz_sha256"]
        obj["changed"] = report["changed_sites"]
        obj["selection"] = report.get("source_box_rc_hw", obj["box"])
        if "edge" in report:
            obj["direction"] = report["edge"]
        if report["refit"]:
            obj["prior_cross"] = report["previous_guide_intersections"]["cross_any"]
            obj["quads"] = report["quads"]
    if "ct" in report:
        obj["ct_status"] = report["ct"]["status"]
    source = (ROOT/"stack.html").read_text()
    assert source.count("@@STACK@@") == 1
    payload = json.dumps(obj, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    with dest.open("x", encoding="utf-8") as f:
        f.write(source.replace("@@STACK@@", payload))
    print("ZYX origin:", obj["origin"], "shape:", SIZE, "data SHA-256:", obj["data_id"])
    print("Total nonzero CT voxels:", np.count_nonzero(raw), "witnesses on proposal:", np.count_nonzero(flags&2))


def local(review, ct, center, out, guides=None, *, opening=None):
    report, suggested = candidate(review)
    if ct is None or not ct.is_dir():
        raise ValueError("Supply the native local Zarr ARRAY directory (usually ...zarr/0)")
    volume = LocalScan(ct, report["shape_zyx"], pitch=report["voxel_um"])
    region = bounds(volume.shape, center if center is not None else suggested)
    raw = volume.region(region)
    fit = report.get("ct", {})
    if fit.get("factor") == 1:
        recorded = fit["decoded_chunks"]
        overlap = volume.digests.keys() & recorded.keys()
        if (volume.metadata_hash != fit["zarray_sha256"] or not overlap
                or any(volume.digests[k] != recorded[k] for k in overlap)):
            raise ValueError("Use the native CT array from the fit with unchanged overlapping blocks")
    flags = mask_block(review, report, region)
    if guides:
        flags |= guide_sections(guides, report, region)
    render(out, report, region, raw, flags, opening=opening)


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


def largest_error(case, fitted, report, region, flags):
    """Select retrospectively from *all* reviewable large openings, never by CT appearance."""
    from solver import normals

    with (ROOT/"evidence/exports.csv").open(newline="") as f:
        offers = {r["case"] for r in csv.DictReader(f) if r["decision"] == "REVIEW"}
    with (ROOT/"repair/results/holdout.csv").open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["case"] in offers and r["method"] == "guided"]
    worst = max(rows, key=lambda r: float(r["max_normal_um"]))
    if len(offers) != len(rows) or len(rows) != 232 or case.name != worst["case"]:
        raise ValueError("The largest-error selection changed")
    with (ROOT/"triage/out_of_fold.csv").open(newline="") as f:
        queue = [r for r in csv.DictReader(f) if r["case"] in offers and r["scroll"] == case.scroll]
    queue.sort(key=lambda r: (-float(r["learned"]), r["case"]))
    rank = next(i for i, r in enumerate(queue, 1) if r["case"] == case.name)
    ref = case.xyz.astype(float)
    delta = (fitted - ref)*report["voxel_um"]
    error = abs(np.sum(delta*normals(ref), axis=-1))
    index = np.unravel_index(error.argmax(), error.shape)
    if (not case.missing[index] or abs(error[index]-float(worst["max_normal_um"])) > .01
            or abs(error[case.missing].mean()-float(worst["mean_normal_um"])) > .01
            or (error > 100).sum() != int(worst["over100"]) or (rank, len(queue)) != (3, 66)):
        raise ValueError("Fitted error or recorded queue changed")
    def endpoint(p, bit):
        xyz = np.rint(p).astype(int)
        zyx = xyz[::-1] - [s.start for s in region]
        if np.any(zyx < 0) or np.any(zyx >= SIZE) or not flags[tuple(zyx)] & bit:
            raise ValueError("Rounded endpoint has no corresponding mask witness in this stack")
        return xyz.tolist()
    return dict(case=case.name, reviewed=len(rows), max_um=round(float(error[index]), 4),
                mean_um=round(float(error[case.missing].mean()), 4), above=int((error > 100).sum()),
                xyz_um=round(float(np.linalg.norm(delta[index])), 4),
                site_rc=[case.row+int(index[0]), case.col+int(index[1])],
                reference_xyz=endpoint(ref[index], 16), proposal_xyz=endpoint(fitted[index], 2),
                queue_rank=rank, queue_size=len(queue))


def example(cache, fetch, out, failure=False):
    # The first scheduled square and the retrospective extreme have different roles.
    scroll, turn = "PHerc0139", 55 if failure else 26
    cache = cache.resolve()
    shape = SHAPE[scroll]
    region = bounds(shape, (4352, 2816, 6979) if failure else (2714, 2660, 2381))
    keys = set(product(*(range(s.start//128, (s.stop-1)//128+1) for s in region)))
    paths = [folder(cache, scroll, w) for w in (turn-1, turn, turn+1)]
    requests = [job for job in mesh_jobs(cache, "test") if job[1].parent in paths]
    if len(requests) != 12:
        raise ValueError("Incomplete example mesh set")
    if failure:
        from fresh_data import acquire
        extra = acquire(cache, "scan", fetch=fetch, directory=ROOT/"evidence/failure")
        if set(extra) != {k for k, _, _ in jobs(cache, scroll, keys)}:
            raise ValueError("Incorrect retrospective CT keys")
    else:
        requests.extend(jobs(cache, scroll, keys))
    if any(cache not in p.resolve().parents or p.is_symlink() for _, p, _ in requests):
        raise ValueError("Unexpected cache path")
    if fetch:
        fetch_all(requests, cache)
    pinned = json.loads((ROOT/"repair/sha256.json").read_text())
    for key, path, _ in requests:
        if digest(path) != pinned[key]:
            raise ValueError(f"Unexpected object: {key}")
    original, step, guides = load_triplet(cache, scroll, turn)
    case = next(c for c in sample(original, step, scroll, turn, 75) if c.index == (16 if failure else 0))
    h, w = case.missing.shape
    if (case.row, case.col, h, w) != ((280, 299, 19, 39) if failure else (27, 98, 31, 31)):
        raise ValueError("Seeded example moved")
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
        detail = largest_error(case, pred["guided"], report, region, bits) if failure else None
        if detail:
            print(json.dumps(detail, indent=2))
        render(out, report, region, raw, bits, demo=True, failure=detail)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--review", type=Path, help="Output directory from inspect_gap.py")
    mode.add_argument("--example", action="store_true", help="First held-out square on PHerc0139")
    mode.add_argument("--failure", action="store_true", help="Largest site error among 232 large-gap review copies")
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument("--fetch", action="store_true", help="Download pinned example inputs")
    p.add_argument("--ct", type=Path, help="Local native ZYX uint8 Zarr array for --review")
    p.add_argument("--guides", type=Path, nargs=2, metavar=("A", "B"),
                   help="Also show sections of both original guide charts in fit order")
    p.add_argument("--xyz", type=int, nargs=3, help="Native voxel XYZ to center, default near gap center")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.out.exists() or a.out.is_symlink() or a.out.suffix.lower() != ".html":
        p.error("Choose a new .html file")
    try:
        if a.example or a.failure:
            if a.ct or a.guides or a.xyz is not None:
                p.error("Example uses a fixed CT and location")
            example(a.cache, a.fetch, a.out, failure=a.failure)
        else:
            if a.fetch or not a.ct or any(q.resolve() in a.out.resolve().parents
                                          for q in (a.ct, a.review, *(a.guides or []))):
                p.error("Use a local --ct and an output outside the input folders; --fetch is for the example")
            local(a.review, a.ct, a.xyz, a.out, a.guides)
    except (ValueError, OSError, RuntimeError, KeyError, TypeError, IndexError, ArithmeticError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
