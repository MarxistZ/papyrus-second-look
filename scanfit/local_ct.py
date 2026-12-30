"""Strict local ZYX scan reader for the one-step CT refinement.

Only use a matched scan in the same coordinate frame. A zero on disk and an
unavailable block are different: a missing block must never attract the fit.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from profile_flow import locked
from ct import grid


def attributes(path):
    if not path.exists() and not path.is_symlink():
        return {}
    if not path.is_file() or path.is_symlink() or path.stat().st_size > 1_000_000:
        raise ValueError("Unexpected Zarr attributes")
    data = json.loads(path.read_text())
    if not isinstance(data, dict):
        raise ValueError("Expected a Zarr attributes object")
    return data


def declared_frame(path, factor, pitch):
    """Support the Challenge's relative-scale NGFF and absolute micrometres."""
    parent = attributes(path.parent/".zattrs")
    if "multiscales" not in parent:
        return "manual"
    try:
        matches = [(s, d) for s in parent["multiscales"] for d in s["datasets"]
                   if d["path"] == path.name]
        if len(matches) != 1:
            raise ValueError("No unique multiscale dataset for this CT path")
        scale, dataset = matches[0]
        axes = scale["axes"]
        if ([a["name"] for a in axes] != list("zyx") or any(a.get("type") != "space" for a in axes)
                or scale.get("coordinateTransformations")):
            raise ValueError("Expected untransformed spatial axes Z, Y, X")
        units = [a.get("unit") for a in axes]
        if units == [None]*3:
            expected, frame = factor, "relative to native voxels"
        elif units == ["micrometer"]*3 and pitch is not None:
            expected, frame = pitch*factor, "micrometer"
        else:
            raise ValueError("Expected relative scale or a known pitch in micrometres")
        transforms = dataset["coordinateTransformations"]
        if len(transforms) != 1 or transforms[0]["type"] != "scale":
            raise ValueError("Unsupported CT origin or transform")
        values = transforms[0]["scale"]
        if (len(values) != 3 or any(type(v) not in (int, float)
                                    or not math.isclose(v, expected, rel_tol=1e-5) for v in values)):
            raise ValueError("CT scale disagrees with the specified pitch or factor")
    except (TypeError, KeyError, IndexError, AttributeError, OverflowError) as exc:
        raise ValueError("Malformed multiscale description for the CT array") from exc
    return frame


class LocalScan:
    """A local, scalar, uint8 Zarr v2 array, not an entire multiscale group."""

    def __init__(self, path, expected_shape, *, factor=1, pitch=None):
        self.path = Path(path).resolve()
        meta = self.path / ".zarray"
        if not meta.is_file() or meta.is_symlink() or meta.stat().st_size > 65_536:
            raise ValueError("Choose a local Zarr v2 ARRAY directory containing .zarray")
        raw = meta.read_bytes()
        data = json.loads(raw)
        if not isinstance(data, dict):
            raise ValueError("Invalid array metadata")
        shape = data.get("shape")
        chunks = data.get("chunks")
        if (not isinstance(shape, list) or len(shape) != 3
                or not isinstance(chunks, list) or len(chunks) != 3
                or any(type(v) is not int or not 0 < v < 2**31 for v in shape + chunks)
                or list(expected_shape) != shape or math.prod(chunks) > 256**3
                or data.get("zarr_format") != 2 or data.get("dtype") != "|u1"
                or data.get("order") != "C" or data.get("filters") not in (None, [])):
            raise ValueError("Expected the specified ZYX shape, C-order uint8 Zarr v2, no filters")
        local = attributes(self.path/".zattrs")
        if local.get("_ARRAY_DIMENSIONS", list("zyx")) != list("zyx"):
            raise ValueError("Scan axes must be Z, Y, X")
        self.frame = declared_frame(self.path, factor, pitch)
        self.shape = np.array(shape, dtype=np.int64)
        self.chunks = np.array(chunks, dtype=np.int64)
        self.separator = data.get("dimension_separator", ".")
        if self.separator not in (".", "/"):
            raise ValueError("Unsupported chunk separator")
        self.compressor = data.get("compressor")
        if self.compressor is not None and (
                not isinstance(self.compressor, dict)
                or self.compressor.get("id") not in ("blosc", "zstd", "zlib", "gzip")):
            raise ValueError("Use raw, blosc, zstd, zlib or gzip chunks")
        self.metadata_hash = hashlib.sha256(raw).hexdigest()
        self.digests = {}

    def read(self, key):
        name = self.separator.join(map(str, key))
        path = self.path / name
        if not path.is_file() or path.resolve() != path:
            raise ValueError(f"CT block {name} unavailable. Obtain the complete crop; no fill assumed.")
        count = int(self.chunks.prod())
        if not 0 < path.stat().st_size <= 2 * count + 65536:
            raise ValueError(f"Unexpected CT block size at {name}")
        raw = path.read_bytes()
        if self.compressor is not None:
            try:
                import numcodecs
            except ImportError as exc:
                raise ValueError("Compressed scans need numcodecs; install the viewer dependencies") from exc
            try:
                raw = numcodecs.get_codec(self.compressor).decode(raw)
            except Exception as exc:
                raise ValueError(f"Cannot decode CT block {name}") from exc
        if len(raw) != count:
            raise ValueError(f"Truncated or oversized CT block {name}")
        self.digests[name] = hashlib.sha256(raw).hexdigest()
        return np.frombuffer(raw, dtype=np.uint8).reshape(tuple(self.chunks))

    def prepare(self, sites):
        # Include both trilinear neighbours of every point along every ray.
        # The six-voxel margin bounds axial displacement, even for oblique rays.
        pos = sites.reshape(-1, 3)[:, ::-1].astype(np.float64)
        if not np.isfinite(pos).all() or np.any(pos < 6) or np.any(pos >= self.shape - 7):
            raise ValueError("CT profile envelope extends outside the array")
        first = np.floor(pos - 6).astype(np.int64)
        last = np.floor(pos + 6).astype(np.int64) + 1
        lower, upper = first // self.chunks, last // self.chunks
        start, stop = first.min(axis=0), last.max(axis=0) + 1
        if math.prod(map(int, stop - start)) > 512_000_000:
            raise ValueError("CT crop too large; use a smaller window")
        # Small chunk shapes can span more than two chunks along a ray.
        pairs = np.unique(np.column_stack((lower, upper)), axis=0)
        keys = set()
        for bounds in pairs:
            ranges = (range(a, b+1) for a, b in zip(bounds[:3], bounds[3:]))
            keys.update(itertools.product(*ranges))
            if len(keys) > 8192:
                raise ValueError("Too many CT blocks for one crop")
        self.digests = {}
        self.offset = start
        self.volume = np.zeros(tuple(stop-start), dtype=np.uint8)
        self.loaded = np.zeros(tuple(upper.max(axis=0)-lower.min(axis=0)+1), dtype=bool)
        self.origin = lower.min(axis=0)
        for key in sorted(keys):
            edge = np.array(key)*self.chunks
            lo, hi = np.maximum(start, edge), np.minimum(stop, edge+self.chunks)
            src = tuple(map(slice, lo-edge, hi-edge))
            dst = tuple(map(slice, lo-start, hi-start))
            self.volume[dst] = self.read(key)[src]
            self.loaded[tuple(np.array(key)-self.origin)] = True

    def sample(self, xyz):
        absolute = xyz[..., ::-1].astype(np.float64)
        loc = absolute - self.offset
        if (not np.isfinite(loc).all() or np.any(loc < 0)
                or np.any(loc >= np.array(self.volume.shape)-1)):
            raise ValueError("Ray outside CT crop")
        lo = absolute.astype(np.int64)
        low, high = lo // self.chunks - self.origin, (lo + 1) // self.chunks - self.origin
        # Check the sparse crop explicitly, including straddled chunk corners.
        if not self.loaded[tuple(np.moveaxis(low, -1, 0))].all():
            raise ValueError("Missing interpolation block")
        boundary = (low != high).any(axis=-1)
        if boundary.any():
            low, high = low[boundary], high[boundary]
            for bits in range(1, 8):
                idx = tuple((high if bits & (1 << i) else low)[:, i] for i in range(3))
                if not self.loaded[idx].all():
                    raise ValueError("Missing interpolation block")
        return ndi.map_coordinates(self.volume, np.moveaxis(loc, -1, 0), order=1, output=np.float32)

    def region(self, slices):
        """Read a review cube, requiring every intersecting local block."""
        start = np.array([s.start for s in slices])
        stop = np.array([s.stop for s in slices])
        if (np.any(start < 0) or np.any(stop > self.shape) or np.any(start >= stop)
                or math.prod(map(int, stop-start)) > 16_777_216):
            raise ValueError("Invalid viewing region")
        ranges = [range(a, b+1) for a, b in zip(start//self.chunks, (stop-1)//self.chunks)]
        if math.prod(map(len, ranges)) > 8192:
            raise ValueError("Too many chunks for this region")
        data = np.empty(tuple(stop-start), dtype=np.uint8)
        for key in itertools.product(*ranges):
            edge = np.array(key)*self.chunks
            lo, hi = np.maximum(start, edge), np.minimum(stop, edge+self.chunks)
            src = tuple(map(slice, lo-edge, hi-edge))
            dst = tuple(map(slice, lo-start, hi-start))
            data[dst] = self.read(key)[src]
        return data

    def provenance(self):
        digest = hashlib.sha256(json.dumps(self.digests, sort_keys=True).encode()).hexdigest()
        return {"zarray_sha256": self.metadata_hash, "ct_chunks": len(self.digests),
                "decoded_manifest_sha256": digest, "shape_zyx": self.shape.tolist(),
                "declared_scale": self.frame, "decoded_chunks": self.digests.copy()}


def refinement(path, native_shape, factor, pitch=None):
    """Return a callable for repair.run; do not read scan blocks for a held base."""
    if type(factor) is not int or factor not in (1, 2, 4):
        raise ValueError("CT downsampling must be 1, 2 or 4")
    shape = [(n + factor - 1)//factor for n in native_shape]
    volume = LocalScan(path, shape, factor=factor, pitch=pitch)

    def adjust(base, missing):
        volume.prepare(grid(base/factor, 8)[0])
        result, log = locked(base, missing, volume.sample, factor)
        amount = np.linalg.norm(result[missing] - base[missing], axis=-1)
        log["actual_mean_voxels"] = float(amount.mean()/factor)
        return result, {"method": "profile-flow-v1", "factor": factor, "fraction": .5,
                        **log, **volume.provenance()}
    return adjust
