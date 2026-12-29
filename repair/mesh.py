"""Minimal, strict reader/writer for four-file TIFXYZ patches."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
import uuid

import numpy as np
import tifffile


def valid(x):
    return (x[..., 2] > 0) & (x[..., 0] >= 0) & (x[..., 1] >= 0) & np.isfinite(x).all(axis=-1)


def bounds(x):
    points = x[valid(x)]
    return np.stack((points.min(axis=0), points.max(axis=0))).tolist()


def read(path):
    path = Path(path)
    files = {p.name for p in path.iterdir() if p.name.lower().endswith((".tif", ".tiff"))}
    if files != {"x.tif", "y.tif", "z.tif"}:
        raise ValueError(f"{path}: expected exactly x/y/z.tif; masks and side channels are unsupported")
    meta = json.loads((path / "meta.json").read_text())
    scale = np.asarray(meta["scale"], dtype=float)
    if meta["format"] != "tifxyz" or scale.shape != (2,) or not np.isfinite(scale).all() or np.any(scale <= 0):
        raise ValueError(f"{path}: expected tifxyz with finite, positive two-axis scale")
    if "components" in meta or "wrapfill" in meta:
        raise ValueError(f"{path}: use an original single surface")
    xyz = []
    for name in "xyz":
        with tifffile.TiffFile(path / f"{name}.tif") as t:
            page = t.pages[0]
            if len(t.pages) != 1 or page.dtype != np.float32 or len(page.shape) != 2 or page.size > 10_000_000:
                raise ValueError(f"{path}: need one float32 plane, at most ten million samples")
            xyz.append(page.asarray(maxworkers=1))
    x = np.stack(xyz, axis=-1)
    if not (valid(x) | (x == -1).all(-1)).all():
        raise ValueError(f"{path}: unsupported invalid vertices; expected (-1,-1,-1)")
    return x, meta


def write(path, x, scale, provenance=None):
    """Write and verify a new chart. Do not copy computed fields from a parent."""
    path = Path(path)
    if path.exists():
        raise FileExistsError(path)
    x = np.asarray(x, dtype=np.float32)
    if not valid(x).any() or not (valid(x) | (x == -1).all(-1)).all():
        raise ValueError("Non-canonical coordinates")
    meta = {"format": "tifxyz", "type": "seg", "uuid": str(uuid.uuid4()),
            "scale": list(map(float, scale)), "bbox": bounds(x)}
    if provenance is not None:
        meta["wrapfill"] = provenance
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as scratch:
        temp = Path(scratch) / "grid"
        temp.mkdir()
        for c, name in enumerate("xyz"):
            plane = np.ascontiguousarray(x[..., c])
            target = temp / f"{name}.tif"
            tifffile.imwrite(target, plane, metadata=None, photometric="minisblack")
            if not np.array_equal(plane.view("u4"), tifffile.imread(target, maxworkers=1).view("u4")):
                raise ValueError(f"{name} plane did not round trip")
        (temp / "meta.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
        if path.exists():
            raise FileExistsError(path)
        temp.rename(path)
    return meta
