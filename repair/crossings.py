"""Extra export veto: strict, non-coplanar intersections with either guide.

This is separate from the estimator and its pre-specified review statistics.
It cannot establish the correct sheet in a damaged stack.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from mesh import valid
from solver import dot


def quads(xyz, touched=None):
    v = valid(xyz) if touched is None else touched
    a, b, c, d = v[:-1, :-1], v[1:, :-1], v[1:, 1:], v[:-1, 1:]
    active = a & b & c & d if touched is None else a | b | c | d
    corners = [p[active] for p in (xyz[:-1, :-1], xyz[1:, :-1], xyz[1:, 1:], xyz[:-1, 1:])]
    return np.stack(corners, axis=1)


def through(a, b):
    """Does an edge of triangle a pierce the open interior of b?"""
    e1, e2 = b[:, 1] - b[:, 0], b[:, 2] - b[:, 0]
    hit = np.zeros(len(a), bool)
    for k in range(3):
        edge = a[:, (k+1) % 3] - a[:, k]
        delta = a[:, k] - b[:, 0]
        p = np.cross(edge, e2)
        det = dot(e1, p)
        q = np.cross(delta, e1)
        eps = 1e-8
        ok = abs(det) > 1e-11
        div = np.where(ok, det, 1.)
        u, v, t = dot(delta, p) / div, dot(edge, q) / div, dot(e2, q) / div
        hit |= ok & (u > eps) & (v > eps) & (u+v < 1-eps) & (t > eps) & (t < 1-eps)
    return hit


class GuideFaces:
    """Index whole guide quads once. Query both choices of chart diagonal."""

    def __init__(self, xyz, step):
        self.step = step
        self.faces = quads(xyz)
        if not len(self.faces):
            raise ValueError("No intact guide faces")
        centers = self.faces.mean(axis=1, dtype=np.float64)
        radius2 = np.zeros(len(self.faces), dtype=np.float64)
        for k in range(4):
            delta = self.faces[:, k] - centers
            radius2 = np.maximum(radius2, dot(delta, delta))
        # A few extreme edges (e.g. on w054) must not inflate every query,
        # and must not be silently discarded. Test their boxes separately.
        self.extra = np.flatnonzero(radius2 > (2*step)**2)
        if len(self.extra) > 500:
            raise ValueError("Many anomalously stretched guide faces; crop the guide")
        self.common = np.flatnonzero(radius2 <= (2*step)**2)
        self.radius = float(np.sqrt(radius2[self.common].max(initial=0.)))
        self.index = cKDTree(centers[self.common])

    def intersect(self, xyz, mask):
        faces = quads(xyz, mask).astype(float)
        centers = faces.mean(axis=1)
        radii = np.sqrt(dot(faces - centers[:, None], faces - centers[:, None])).max(axis=1)
        hits = self.index.query_ball_point(centers, radii + self.radius + 1e-6, return_length=True)
        if hits.sum() > 250_000:
            raise ValueError("Too many intersecting bounds; crop to a smaller region")
        left = np.repeat(np.arange(len(faces)), hits)
        indices = self.index.query_ball_point(centers, radii + self.radius + 1e-6)
        right = self.common[np.concatenate(indices).astype(int)]
        if len(self.extra):
            large = self.faces[self.extra]
            overlap = ((faces.max(1)[:, None] > large.min(1)) &
                       (faces.min(1)[:, None] < large.max(1))).all(-1)
            u, v = np.nonzero(overlap)
            left = np.r_[left, u]
            right = np.r_[right, self.extra[v]]
        result = np.zeros((2, 2, len(faces)), bool)
        if not len(left):
            return result
        a, b = faces[left], self.faces[right].astype(float)
        keep = ((a.max(1) > b.min(1)) & (b.max(1) > a.min(1))).all(axis=1)
        if not keep.any():
            return result
        left, a, b = left[keep], a[keep]/self.step, b[keep]/self.step
        splits = (((0, 1, 2), (0, 2, 3)), ((0, 1, 3), (1, 2, 3)))
        for i, ta in enumerate(splits):
            for j, tb in enumerate(splits):
                for ca in ta:
                    for cb in tb:
                        pa, pb = a[:, ca, :], b[:, cb, :]
                        result[i, j, left[through(pa, pb) | through(pb, pa)]] = True
        return result


def count_crossings(prediction, mask, faces):
    found = np.logical_or.reduce([g.intersect(prediction, mask) for g in faces])
    return {"quads": found.shape[-1],
            "cross_ac": int(found[0, 0].sum()), "cross_bd": int(found[1, 1].sum()),
            "cross_any": int(found.any(axis=(0, 1)).sum()),
            "cross_all": int(found.all(axis=(0, 1)).sum())}
