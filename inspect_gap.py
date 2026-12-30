"""Fit a bounded hole or edge panel and export a provisional change map."""
import argparse
from array import array
from contextlib import closing
from heapq import merge
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / part) for part in ("repair", "coverage", "triage", "scanfit")]
from repair import fingerprint, read, run as repair_gap
from selection import add_selection, edge_panel, selected_box
from priority import inspect
from surfaces import load
from voxelize import blocks, metadata, run as cover


LEGEND = {
    "1": "witness on original chart",
    "2": "witness on proposed chart",
    "4": "unresolved on original chart",
    "8": "unresolved on proposed chart",
}


def changed_blocks(first, second):
    """Merge ordered sparse dumps with bounded working memory."""
    def tagged(path, shift):
        for key, raw in blocks(path):
            yield key, shift, raw
    streams = merge(tagged(first, 0), tagged(second, 1))
    for key, records in groupby(streams, lambda r: r[0]):
        output = np.zeros(32**3, np.uint8)
        for _, shift, raw in records:
            flags = np.frombuffer(raw, dtype=np.uint8)
            output |= ((flags & 1) << shift) | (((flags & 3) == 2).astype(np.uint8) << (shift+2))
        if output.any():
            yield key, output


def write_map(path, dumps, shape, pitch):
    metadata(path, shape, pitch, "original and proposed coverage bits")
    histogram = np.zeros(16, dtype=np.int64)
    with closing(changed_blocks(*dumps)) as chunks:
        for (x, y, z), data in chunks:
            (path / "0" / f"{z}.{y}.{x}").write_bytes(zlib.compress(data.tobytes(), 2))
            histogram += np.bincount(data, minlength=16)
    histogram[0] = 0
    return {str(i): int(n) for i, n in enumerate(histogram) if n}


def map_digest(path):
    """Bind all sparse data and metadata files to this review's manifest."""
    digest = sha256()
    for f in sorted(path.rglob("*")):
        if f.is_symlink():
            raise ValueError("Unexpected symlink inside a change map")
        if f.is_file():
            digest.update(f.relative_to(path).as_posix().encode("utf-8")+b"\0")
            digest.update(sha256(f.read_bytes()).digest())
    return digest.hexdigest()


def report_digest(record):
    fields = {k: v for k, v in record.items() if k != "report_sha256"}
    data = json.dumps(fields, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256(data.encode("utf-8")).hexdigest()


def raster_input(path, report, scale):
    """Recheck the full target before using its coordinates in the before map."""
    xyz, data = read(path)
    if fingerprint(xyz) != report["target_xyz_sha256"] or data["scale"] != scale:
        raise ValueError("Target changed during fitting")
    if "edge" in report:
        xyz = edge_panel(xyz, report["source_box_rc_hw"], report["edge"])
    if fingerprint(xyz) != report["input_xyz_sha256"][0]:
        raise ValueError("Oriented target does not match fitted input")
    axes = []
    for d in range(3):
        samples = array("f")
        samples.frombytes(xyz[..., d].tobytes())
        axes.append(samples)
    return xyz.shape[1], xyz.shape[0], axes


def process(target, lower, upper, box, shape, pitch, out, *, panel=False, ct=None, ct_factor=1,
            refit=False, edge=None, conflict=None):
    paths = [Path(p).resolve() for p in (target, lower, upper)]
    out = Path(out)
    if out.is_symlink() or out.exists() or any(p in out.resolve().parents for p in paths):
        raise ValueError("Output must be a new folder outside the three input directories")
    if not out.parent.is_dir() or not 0 < pitch < 10000:
        raise ValueError("Need an existing output parent and a positive isotropic pitch in micrometres")
    if not (ROOT/"coverage/.build/cover").is_file():
        raise ValueError("Run make -C coverage first")
    adjust = None
    if ct is not None:
        from local_ct import refinement
        if Path(ct).resolve() in out.resolve().parents:
            raise ValueError("Output must be outside the CT array")
        adjust = refinement(ct, shape, ct_factor, pitch)
    elif ct_factor != 1:
        raise ValueError("--ct-factor requires --ct")
    with TemporaryDirectory(dir=out.parent) as tmp:
        scratch = Path(tmp)
        package = scratch / "output"
        package.mkdir()
        proposed = package / "review.tifxyz"
        report = repair_gap(*paths, box, shape, output=proposed, panel=panel, adjust=adjust,
                            refit=refit, edge=edge, conflict=conflict)
        report["voxel_um"] = pitch
        if report["status"] == "REVIEW":
            raw_meta = (proposed/"meta.json").read_bytes()
            report["meta_sha256"] = sha256(raw_meta).hexdigest()
            meta = json.loads(raw_meta)
            step = pitch / meta["scale"][0]
            report["mesh_step_um"] = step
            report["priority"] = {"status": "UNRANKED", "reason": "Unstudied mesh spacing"}
            if report["panel"] or adjust is not None:
                report["priority"]["reason"] = "No ranking model for edge panels or CT fits"
            elif report["refit"]:
                report["priority"]["reason"] = "Deliberately selected measured region"
            elif 143.9 <= step <= 187.3:
                model = json.loads((ROOT/"triage/model.json").read_text())
                report["priority"] = inspect(model, report)
            row, col, height, width = report["box_rc_hw"]
            # Include the intact collar. Vertex derivatives can change cells
            # on both sides of a rim even when their vertices stay fixed.
            window = (col, row, col + width - 1, row + height - 1)
            dumps = (scratch/"before", scratch/"after")
            reports = []
            before = raster_input(paths[0], report, meta["scale"])
            after = load(proposed)
            if (before[:2] != after[:2] or fingerprint(np.stack(after[2], axis=-1).reshape(
                    after[1], after[0], 3)) != report["output_xyz_sha256"]):
                raise ValueError("Raster inputs disagree with the fitted surfaces")
            for src, dest in zip((before, after), dumps):
                result = cover(src, shape, window=window, depth=28, dump=dest)
                reports.append({k: result[k] for k in ("hit", "uncertain", "cells")})
            histogram = write_map(package/"changes.zarr", dumps, shape, pitch)
            for i, data in enumerate(reports):
                for bit, field in ((1 << i, "hit"), (4 << i, "uncertain")):
                    if data[field] != sum(n for k, n in histogram.items() if int(k) & bit):
                        raise ValueError("Coverage readback inconsistent")
            report["coverage"] = {"window_uv": window, "bits": LEGEND, "nonzero_counts": histogram,
                                  "original": reports[0], "proposal": reports[1],
                                  "map_sha256": map_digest(package/"changes.zarr"),
                                  "purpose": "Compare to raw CT. Proposed changes need human inspection."}
        elif proposed.exists() or report["written"]:
            raise RuntimeError("Unexpected held proposal on disk")
        report["report_sha256"] = report_digest(report)
        (package/"review.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        if out.exists() or out.is_symlink():
            raise FileExistsError(out)
        package.rename(out)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    parser.add_argument("guide_a", type=Path)
    parser.add_argument("guide_b", type=Path)
    add_selection(parser)
    parser.add_argument("--shape-zyx", type=int, nargs=3, required=True)
    parser.add_argument("--voxel-um", type=float, required=True)
    parser.add_argument("--ct", type=Path, help="Apply a bounded half-step using a local uint8 Zarr v2 array")
    parser.add_argument("--ct-factor", type=int, choices=(1, 2, 4), default=1,
                        help="Scan downsampling relative to the native frame (default 1)")
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    try:
        report = process(a.target, a.guide_a, a.guide_b, selected_box(a), a.shape_zyx, a.voxel_um, a.out,
                         panel=a.panel, ct=a.ct, ct_factor=a.ct_factor, refit=a.refit is not None,
                         edge=a.edge, conflict=a.conflict)
    except (ArithmeticError, OSError, ValueError, RuntimeError, KeyError, TypeError) as e:
        parser.error(str(e))
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["status"] == "REVIEW" else 2


if __name__ == "__main__":
    raise SystemExit(main())
