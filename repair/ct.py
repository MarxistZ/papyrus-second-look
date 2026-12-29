"""Independent after-fit CT resampling. Only official uint8, raw 128-cube levels."""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from download import SCANS, fetch_all
from solver import normals

LEVEL = {"PHerc0139": 0, "PHerc0172": 0, "PHerc1667": 2}
SHAPE = {"PHerc0139": (20974, 6621, 6621), "PHerc0172": (20820, 6700, 9100),
         "PHerc1667": (9269, 3808, 3808)}
CHUNK = 128


def grid(xyz, px_per_step):
    """Bicubic samples with endpoints exactly on stored grid vertices."""
    h, w = xyz.shape[:2]
    y, x = np.mgrid[:(h-1)*px_per_step+1, :(w-1)*px_per_step+1] / px_per_step
    grid = np.array([y, x])
    coords = np.stack([ndi.map_coordinates(plane, grid, order=3, mode="nearest", output=np.float32)
                       for plane in xyz.transpose(2, 0, 1)], axis=-1)
    return coords, grid


def profile_grid(xyz, step, scroll):
    factor = 2**LEVEL[scroll]
    pts, uv = grid(xyz / factor, round(step / factor))
    return pts, normals(pts), uv


def needed(paths, margin=0):
    """Chunk coordinates for trilinear interpolation; order ZYX."""
    chunks = set()
    for xyz in paths:
        loc = xyz.reshape(-1, 3)[:, ::-1]
        lo = np.floor(loc - margin).astype(np.int32) // CHUNK
        hi = (np.floor(loc + margin).astype(np.int32) + 1) // CHUNK
        for base in (lo, hi):
            # Encode each chunk with three 10-bit indices, after range checks.
            if (base < 0).any() or (base >= 1024).any():
                raise ValueError("Outside the supported volume extent")
        for k in range(8):
            code = ((hi if k & 4 else lo)[:, 0] << 20) | ((hi if k & 2 else lo)[:, 1] << 10) | (hi if k & 1 else lo)[:, 2]
            for i in np.unique(code):
                chunks.add((int(i >> 20), int((i >> 10) & 1023), int(i & 1023)))
    return chunks


def jobs(cache, scroll, coords):
    level = LEVEL[scroll]
    prefix = SCANS[scroll]["ct"] + f"{level}/"
    for index in sorted(coords):
        if any(i < 0 or i * CHUNK >= n for i, n in zip(index, SHAPE[scroll])):
            raise ValueError(f"Out of scan: {scroll} {index}")
        key = "/".join(map(str, index))
        p = Path(cache) / "ct" / scroll / str(level) / key
        yield prefix + key, p, CHUNK**3


class Crop:
    def __init__(self, cache, scroll, chunks, online=False):
        requests = list(jobs(cache, scroll, chunks))
        if online:
            fetch_all(requests, cache)
        extent = np.array(sorted(chunks))
        self.offset = extent.min(axis=0)
        shape = (extent.max(axis=0) - self.offset + 1) * CHUNK
        if shape.prod() > 850_000_000:
            raise ValueError("Reduce ROI size")
        self.volume = np.zeros(tuple(shape), dtype=np.uint8)
        self.available = np.zeros(tuple(shape // CHUNK), dtype=bool)
        for (_, path, _), idx in zip(requests, extent):
            r = idx - self.offset
            sl = tuple(slice(j*CHUNK, (j+1)*CHUNK) for j in r)
            self.volume[sl] = np.fromfile(path, dtype=np.uint8).reshape((CHUNK,)*3)
            self.available[tuple(r)] = True
        self.scroll = scroll

    def sample(self, xyz):
        loc = xyz[..., ::-1] - (self.offset * CHUNK)
        if np.any(loc < 0) or np.any(loc >= np.array(self.volume.shape) - 1):
            raise ValueError("Requested sample is outside the crop")
        # Never silently substitute the initialization value for an unfetched
        # corner of a trilinear sample (including across a chunk boundary).
        floor = loc.astype(np.int32)
        lo, hi = floor // CHUNK, (floor + 1) // CHUNK
        if not self.available[tuple(np.moveaxis(lo, -1, 0))].all():
            raise ValueError("Missing CT chunk")
        edge = (lo != hi).any(axis=-1)
        if edge.any():
            l, h = lo[edge], hi[edge]
            for bits in range(1, 8):
                indices = tuple((h if bits & (1 << j) else l)[:, j] for j in range(3))
                if not self.available[indices].all():
                    raise ValueError("Missing CT interpolation neighbor")
        return ndi.map_coordinates(self.volume, np.moveaxis(loc, -1, 0), order=1, output=np.float32)


def region_mask(missing, uv):
    return ndi.map_coordinates(missing.astype(np.uint8), uv, order=0).astype(bool)


def compare_texture(crop, reference, pred, missing, step):
    """Compare depth profiles at corresponding hidden UV pixels only."""
    a, na, uv = profile_grid(reference, step, crop.scroll)
    b, nb, _ = profile_grid(pred, step, crop.scroll)
    mask = region_mask(missing, uv)
    ref, estimated = [], []
    for d in (-6, -3, 0, 3, 6):
        ref.append(crop.sample(a[mask] + d * na[mask]))
        estimated.append(crop.sample(b[mask] + d * nb[mask]))
    ref = np.array(ref)
    estimated = np.array(estimated)
    def ncc(a, b):
        if not a.size or not a.std() or not b.std():
            return float("nan")
        return float(np.corrcoef(a.ravel(), b.ravel())[0, 1])
    support = (ref > 0).any(axis=0)
    return {"pixels": int(mask.sum()), "ct_mae": float(abs(ref - estimated).mean()),
            "ct_ncc": ncc(ref, estimated), "nonzero_ref_pixels": int(support.sum()),
            "ct_ncc_nonzero_ref": ncc(ref[:, support], estimated[:, support])}
