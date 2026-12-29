"""Fit one bounded hole and export a sparse, explicitly provisional change map."""
import argparse
from contextlib import closing
from heapq import merge
from itertools import groupby
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / part) for part in ("repair", "coverage", "triage")]
from repair import run as repair_gap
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


def process(target, lower, upper, box, shape, pitch, out):
    paths = [Path(p).resolve() for p in (target, lower, upper)]
    out = Path(out)
    if out.is_symlink() or out.exists() or any(p in out.resolve().parents for p in paths):
        raise ValueError("Output must be a new folder outside the three input directories")
    if not out.parent.is_dir() or not 0 < pitch < 10000:
        raise ValueError("Need an existing output parent and a positive isotropic pitch in micrometres")
    if not (ROOT/"coverage/.build/cover").is_file():
        raise ValueError("Run make -C coverage first")
    with TemporaryDirectory(dir=out.parent) as tmp:
        scratch = Path(tmp)
        package = scratch / "output"
        package.mkdir()
        proposed = package / "review.tifxyz"
        report = repair_gap(*paths, box, shape, output=proposed)
        report["voxel_um"] = pitch
        if report["status"] == "REVIEW":
            meta = json.loads((proposed/"meta.json").read_text())
            step = pitch / meta["scale"][0]
            report["mesh_step_um"] = step
            report["priority"] = {"status": "UNRANKED", "reason": "Unstudied mesh spacing"}
            if 143.9 <= step <= 187.3:
                model = json.loads((ROOT/"triage/model.json").read_text())
                report["priority"] = inspect(model, report)
            row, col, height, width = box
            # Four intact rows/columns surround every gap. Differences in
            # vertex derivatives can change cells on both sides of its rim.
            window = (col, row, col + width - 1, row + height - 1)
            dumps = (scratch/"before", scratch/"after")
            reports = []
            for src, dest in zip((paths[0], proposed), dumps):
                result = cover(load(src), shape, window=window, depth=28, dump=dest)
                reports.append({k: result[k] for k in ("hit", "uncertain", "cells")})
            histogram = write_map(package/"changes.zarr", dumps, shape, pitch)
            for i, data in enumerate(reports):
                for bit, field in ((1 << i, "hit"), (4 << i, "uncertain")):
                    if data[field] != sum(n for k, n in histogram.items() if int(k) & bit):
                        raise ValueError("Coverage readback inconsistent")
            report["coverage"] = {"window_uv": window, "bits": LEGEND, "nonzero_counts": histogram,
                                  "original": reports[0], "proposal": reports[1],
                                  "purpose": "Compare to raw CT. Proposed changes need human inspection."}
        elif proposed.exists() or report["written"]:
            raise RuntimeError("Unexpected held proposal on disk")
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
    parser.add_argument("--box", type=int, nargs=4, required=True, metavar=("ROW", "COL", "HEIGHT", "WIDTH"))
    parser.add_argument("--shape-zyx", type=int, nargs=3, required=True)
    parser.add_argument("--voxel-um", type=float, required=True)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    try:
        report = process(a.target, a.guide_a, a.guide_b, a.box, a.shape_zyx, a.voxel_um, a.out)
    except (ArithmeticError, OSError, ValueError, RuntimeError) as e:
        parser.error(str(e))
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["status"] == "REVIEW" else 2


if __name__ == "__main__":
    raise SystemExit(main())
