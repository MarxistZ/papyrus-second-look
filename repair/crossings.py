"""Strict triangle piercings against guides, the measured chart and the patch.

This is separate from the estimator and its pre-specified review statistics.
It cannot establish the correct sheet in a damaged stack.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from mesh import valid
from solver import dot

SPLITS = (((0, 1, 2), (0, 2, 3)), ((0, 1, 3), (1, 2, 3)))


def quads(xyz, touched=None, bounds=None):
    v = valid(xyz) if touched is None else touched
    a, b, c, d = v[:-1, :-1], v[1:, :-1], v[1:, 1:], v[:-1, 1:]
    active = a & b & c & d if touched is None else a | b | c | d
    corners = (xyz[:-1, :-1], xyz[1:, :-1], xyz[1:, 1:], xyz[:-1, 1:])
    if bounds is not None:
        # Full-chart tests can involve millions of cells. Filter their boxes
        # before copying coordinates or building an index. A cell can cross
        # this window even when all four corners lie outside it.
        if not active.any():
            raise ValueError("No intact faces on this surface")
        low, high = bounds
        for k in range(3):
            parts = [a[..., k] for a in corners]
            active &= np.maximum.reduce(parts) >= low[k]
            active &= np.minimum.reduce(parts) <= high[k]
    return np.stack([p[active] for p in corners], axis=1)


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


def piercings(a, b):
    """Per aligned pair of distinct quads, test both diagonals on each."""
    for i, ta in enumerate(SPLITS):
        for j, tb in enumerate(SPLITS):
            hit = np.zeros(len(a), bool)
            for ca in ta:
                for cb in tb:
                    pa, pb = a[:, ca, :], b[:, cb, :]
                    hit |= through(pa, pb) | through(pb, pa)
            yield i, j, hit


def internal_crossings(xyz, mask, step):
    """Count touched cells pierced by *other* touched cells under any split.

    A quad's two diagonal choices describe alternatives and must never be
    tested against each other. Shared vertices and edges are legal contacts.
    """
    faces = quads(xyz, mask).astype(float)
    if not len(faces):
        return 0
    if len(faces) > 47**2:
        raise ValueError("Internal crossing test requires a bounded patch")
    lo, hi = faces.min(1), faces.max(1)
    hit = np.zeros(len(faces), bool)
    columns = np.arange(len(faces))
    count = 0
    for start in range(0, len(faces), 128):
        rows = columns[start:start+128]
        overlap = rows[:, None] < columns
        for d in range(3):
            overlap &= lo[rows, d, None] < hi[:, d]
            overlap &= hi[rows, d, None] > lo[:, d]
        left, right = np.nonzero(overlap)
        if not len(left):
            continue
        count += len(left)
        if count > 250_000:
            raise ValueError("Too many overlapping patch cells; use a smaller region")
        left += start
        for _, _, found in piercings(faces[left]/step, faces[right]/step):
            hit[left[found]] = True
            hit[right[found]] = True
    return int(hit.sum())


class GuideFaces:
    """Index whole guide quads once. Query both choices of chart diagonal."""

    def __init__(self, xyz, step, *, bounds=None):
        self.step = step
        self.bounds = bounds
        self.faces = quads(xyz, bounds=bounds)
        if bounds is None and not len(self.faces):
            raise ValueError("No intact guide faces")
        centers = self.faces.mean(axis=1, dtype=np.float64)
        radius2 = np.zeros(len(self.faces), dtype=np.float64)
        for k in range(4):
            delta = self.faces[:, k] - centers
            radius2 = np.maximum(radius2, dot(delta, delta))
        # A few extreme edges (e.g. on w054) must not inflate every query,
        # and must not be silently discarded. Test their boxes separately.
        self.extra = np.flatnonzero(radius2 > (2*step)**2)
        self.common = np.flatnonzero(radius2 <= (2*step)**2)
        self.radius = float(np.sqrt(radius2[self.common].max(initial=0.)))
        self.index = cKDTree(centers[self.common])

    def intersect(self, xyz, mask):
        faces = quads(xyz, mask).astype(float)
        if self.bounds is not None:
            lo, hi = self.bounds
            if np.any(faces < lo) or np.any(faces > hi):
                raise ValueError("Query outside the indexed surface region")
        if not len(self.faces) or not len(faces):
            return np.zeros((2, 2, len(faces)), bool)
        centers = faces.mean(axis=1)
        radii = np.sqrt(dot(faces - centers[:, None], faces - centers[:, None])).max(axis=1)
        hits = self.index.query_ball_point(centers, radii + self.radius + 1e-6, return_length=True)
        if hits.sum() > 250_000:
            raise ValueError("Too many intersecting bounds; crop to a smaller region")
        left = np.repeat(np.arange(len(faces)), hits)
        indices = self.index.query_ball_point(centers, radii + self.radius + 1e-6)
        right = self.common[np.concatenate(indices).astype(int)]
        if len(self.extra):
            # Some real charts contain thousands of stretched cells. Use the
            # same strict overlap test, in bounded batches, on every one of
            # them. First discard boxes disjoint from the entire query.
            lo, hi = faces.min(1), faces.max(1)
            outer_lo, outer_hi = lo.min(0), hi.max(0)
            for i in range(0, len(self.extra), 256):
                indices = self.extra[i:i+256]
                large = self.faces[indices]
                a, b = large.min(1), large.max(1)
                keep = ((outer_hi > a) & (outer_lo < b)).all(-1)
                if not keep.any():
                    continue
                overlap = ((hi[:, None] > a[keep]) & (lo[:, None] < b[keep])).all(-1)
                u, v = np.nonzero(overlap)
                if len(left) + len(u) > 250_000:
                    raise ValueError("Too many intersecting bounds; crop to a smaller region")
                left = np.r_[left, u]
                right = np.r_[right, indices[keep][v]]
        result = np.zeros((2, 2, len(faces)), bool)
        if not len(left):
            return result
        a, b = faces[left], self.faces[right].astype(float)
        keep = ((a.max(1) > b.min(1)) & (b.max(1) > a.min(1))).all(axis=1)
        if not keep.any():
            return result
        left, a, b = left[keep], a[keep]/self.step, b[keep]/self.step
        for i, j, hit in piercings(a, b):
            result[i, j, left[hit]] = True
        return result


def count_crossings(prediction, mask, faces):
    found = np.logical_or.reduce([g.intersect(prediction, mask) for g in faces])
    return {"quads": found.shape[-1],
            "cross_ac": int(found[0, 0].sum()), "cross_bd": int(found[1, 1].sum()),
            "cross_any": int(found.any(axis=(0, 1)).sum()),
            "cross_all": int(found.all(axis=(0, 1)).sum())}
