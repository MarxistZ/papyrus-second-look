"""Exact planar sections of triangulated charts and fixed-Z CT view grids."""
from __future__ import annotations

import numpy as np

from ct import LEVEL, needed, profile_grid


def cut(xyz, z, mask=None):
    """Intersect both triangles of each quad (fixed NW-SE diagonal) with Z=z."""
    pieces = []
    active = ((mask[1:, 1:] | mask[:-1, 1:] | mask[1:, :-1] | mask[:-1, :-1])
              if mask is not None else np.ones((xyz.shape[0]-1, xyz.shape[1]-1), bool))
    a, b, c, d = [p[active] for p in (xyz[:-1, :-1], xyz[1:, :-1], xyz[1:, 1:], xyz[:-1, 1:])]
    for tri in ((a, b, c), (a, c, d)):
        v = np.stack(tri, axis=1)
        mask_z = (v[..., 2].min(axis=1) <= z) & (v[..., 2].max(axis=1) > z)
        w = v[mask_z & (v[..., 2].min(axis=1) > 0)]
        u = np.roll(w, -1, axis=1)
        cross = (u[..., 2] > z) != (w[..., 2] > z)
        start, end = w[cross], u[cross]
        t = (z - start[:, 2]) / (end[:, 2] - start[:, 2])
        pieces.append((start[:, :2] + t[:, None] * (end[:, :2] - start[:, :2])).reshape(-1, 2, 2))
    return np.concatenate(pieces)


class Section:
    """Rotate only within XY. The rectangle is selected from the reference."""

    def __init__(self, case, fraction=.5):
        factor = 2**LEVEL[case.scroll]
        reference = case.xyz / factor
        self.factor = factor
        self.z = round(float(np.quantile(reference[..., 2][case.missing], fraction)))
        lines = cut(reference, self.z, case.missing).reshape(-1, 2)
        if len(lines) < 2:
            raise ValueError(f"Empty section: {case.name}")
        self.origin = lines.mean(axis=0)
        _, _, v = np.linalg.svd(lines - self.origin, full_matrices=False)
        u = v[0] * (1 if v[0, 0] >= 0 else -1)
        self.rotate = np.array([[u[0], u[1]], [-u[1], u[0]]])
        proj = (lines - self.origin) @ self.rotate.T
        middle = .5 * (proj.min(axis=0) + proj.max(axis=0))
        self.origin += middle @ self.rotate
        size = np.ptp(proj, axis=0)
        self.width = max(size[0] + 36, (size[1]+54) * 2.5, 180.)

    def plane(self, pixels=520):
        y, x = np.mgrid[0:round(.4*pixels), 0:pixels]
        grid = np.stack((x - .5*pixels, y - .2*pixels), axis=-1)
        xy = self.origin + (grid * (self.width / pixels)) @ self.rotate
        return np.dstack((xy, np.full(x.shape, self.z))).astype(np.float32)

    def lines(self, xyz, pixels=520, mask=None):
        points = cut(xyz / self.factor, self.z, mask)
        return (points - self.origin) @ self.rotate.T * (pixels / self.width) + [.5*pixels, .2*pixels]


def required_chunks(case, surfaces, section):
    chunks = needed([section.plane()])
    for surface in surfaces:
        xyz, _, _ = profile_grid(surface, case.step, case.scroll)
        chunks |= needed([xyz], margin=6.)
    return chunks
