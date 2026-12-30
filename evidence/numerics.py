"""Separate implementations of the CT correction, scores and review tests.

Uses no project imports. Coordinates are XYZ in level-zero voxels unless noted.
SPDX-License-Identifier: MIT; see README.md for CC BY-NC 4.0 data terms.
"""
from __future__ import annotations

from functools import lru_cache
from itertools import product

import numpy as np
from scipy import linalg, ndimage, sparse
from scipy.spatial import KDTree


def length(v):
    return np.sqrt((v * v).sum(-1))


def normalized(v):
    return v / np.maximum(length(v)[..., None], 1e-10)


def inner(a, b):
    return (a * b).sum(-1)


def normal(x):
    # Half steps at the boundaries also cancel on normalization.
    p = np.pad(x, ((1, 1), (1, 1), (0, 0)), mode="edge")
    return normalized(np.cross(p[2:, 1:-1] - p[:-2, 1:-1], p[1:-1, 2:] - p[1:-1, :-2]))


def corners(x):
    return np.stack((x[:-1, :-1], x[1:, :-1], x[1:, 1:], x[:-1, 1:]), axis=2)


def shape_test(x, reference, hole, step):
    selected = corners(hole).any(-1)
    n = normalized(corners(normal(reference))[selected].sum(1))
    q = corners(x.astype(float))[selected]
    sides = np.roll(q, -1, axis=1) - q
    tri = np.cross(sides, -np.roll(sides, 1, axis=1))
    cos = inner(normalized(tri), n[:, None])
    lengths = []
    for axis in (0, 1):
        valid = np.diff(hole.astype(float), axis=axis) != 0
        valid |= np.take(hole, range(hole.shape[axis] - 1), axis=axis)
        lengths.extend(length(np.diff(x, axis=axis)[valid]) / step)
    return float(min(lengths)), float(max(lengths)), cos.min(), int((cos <= 0).sum())


def errors(proposal, truth, hole, pitch, step):
    ref = truth.astype(float)
    delta = (proposal[hole].astype(float) - ref[hole]) * pitch
    nerr = abs(inner(delta, normal(ref)[hole]))
    dist = length(delta)
    small, big, _, count = shape_test(proposal, ref, hole, step)
    return dict(mean_normal_um=nerr.mean(), p95_normal_um=np.quantile(nerr, .95),
                max_normal_um=nerr.max(), mean_xyz_um=dist.mean(), mse_xyz_um2=inner(delta, delta).mean(),
                over50=int((nerr > 50).sum()), over100=int((nerr > 100).sum()),
                over150=int((nerr > 150).sum()), flips_ref=count, short=small, long=big)


@lru_cache(maxsize=5)
def stiffness(shape):
    """Free plate via products of 1-D Gram matrices."""
    def gram(n, order):
        d = np.diff(np.eye(n), n=order, axis=0)
        return sparse.csr_matrix(d.T @ d)
    h, w = shape
    return sum(coef * sparse.kron(gram(h, i), gram(w, j), format="csr")
               for i, j, coef in ((0, 2, 1), (2, 0, 1), (1, 1, 2)))


def plate(source, hole, step):
    m = hole.ravel()
    k = stiffness(hole.shape)[m]
    p = source.reshape(-1, 3).astype(float) / step
    p[m] = linalg.solve(k[:, m].toarray(), -(k[:, ~m] @ p[~m]), assume_a="pos")
    return p.reshape(source.shape)


class GuideCheck:
    def __init__(self, xyz, step):
        ok = xyz[..., 2] > 0
        full = ndimage.convolve(ok.astype("i1"), np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]]),
                                mode="constant") == 5
        self.tree = KDTree(xyz[full].astype(float) / step)
        self.normals = normal(xyz)[full].astype(float)
        self.faces = corners(xyz)[corners(ok).all(-1)]
        self.lo, self.hi = self.faces.min(1), self.faces.max(1)

    def plane(self, x, n):
        dist, nearest = self.tree.query(x, workers=1)
        g = self.normals[nearest]
        v = self.tree.data[nearest] - x
        angle, height = inner(g, n), inner(v, g)
        residual = length(v - height[..., None] * g)
        certainty = (np.interp(abs(angle), [.3, .9], [0, 1]) *
                     np.interp(residual, [.8, 1.7], [1, 0]) * np.interp(dist, [14, 20], [1, 0]))
        return np.sign(angle) * height / np.maximum(.7, abs(angle)), certainty

    def touching(self, left):
        """Two AABB passes, without the production centroid/radius index."""
        lower, upper = left.min(1), left.max(1)
        near = np.flatnonzero(((self.lo < upper.max(0)) & (self.hi > lower.min(0))).all(-1))
        if not len(near):
            return
        lo, hi = self.lo[near], self.hi[near]
        for start in range(0, len(left), 128):
            sl = slice(start, start+128)
            i, j = np.nonzero(((lower[sl, None] < hi) & (upper[sl, None] > lo)).all(-1))
            if len(i):
                yield i+start, self.faces[near[j]]


def pierce(p, tri):
    """First intersect segments with the plane, then test barycentric areas."""
    eps = 1e-8
    u, v = tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]
    axis = np.cross(u, v)
    rel = p - tri[:, :1]
    h = inner(rel, axis[:, None])
    den = h - np.roll(h, -1, axis=1)
    t = h / np.where(abs(den) > 1e-11, den, np.inf)
    i, j = np.nonzero((t > eps) & (t < 1-eps))
    hit = np.zeros(len(p), bool)
    if i.size:
        x = rel[i, j] * (1-t[i, j, None]) + rel[i, (j+1) % 3] * t[i, j, None]
        n = axis[i]
        a = inner(np.cross(x, v[i]), n)
        b = inner(np.cross(u[i], x), n)
        c = inner(n, n)
        hit[i[(a > eps*c) & (b > eps*c) & (a+b < (1-eps)*c)]] = True
    return hit


def crossings(x, hole, step, guides):
    q = corners(x)[corners(hole).any(-1)].astype(float)
    hits = np.zeros((len(q), 2, 2), bool)
    # A triangle is identified by its omitted corner. Odd omissions use AC.
    for g in guides:
        for qid, other in g.touching(q):
            a, b = q[qid] / step, other.astype(float) / step
            for l, r in product(range(4), repeat=2):
                src, dst = np.delete(a, l, axis=1), np.delete(b, r, axis=1)
                found = pierce(src, dst) | pierce(dst, src)
                hits[qid[found], 1-l % 2, 1-r % 2] = True
    return dict(quads=len(q), cross_ac=int(hits[:, 0, 0].sum()), cross_bd=int(hits[:, 1, 1].sum()),
                cross_any=int(hits.any((1, 2)).sum()), cross_all=int(hits.all((1, 2)).sum()))


def decision(source, x, hole, step, guides, converged, crossed):
    """Recompute the plate, support, order, rim, fold and clearance thresholds."""
    seed = plate(source, hole, step)
    ring = (ndimage.distance_transform_cdt(~hole, metric="taxicab") <= 3) & ~hole

    def heights(p):
        n = normal(p)
        a, b = [g.plane(p, n) for g in guides]
        if np.median((a[0]-b[0])[ring]) > 0:
            a, b = b, a
        return *a, *b

    low, q1, high, q2 = heights(seed)
    samples = np.concatenate((-low[ring & (q1 > .5)], high[ring & (q2 > .5)]))
    scale = np.clip(np.median(samples), 1, 4) if samples.size else 1.
    low, q1, high, q2 = heights(x / step)
    width = high-low
    usable = (q1*q2 > .4) & (width > .25) & (width < 5*scale)
    clear = usable & (low < -.08) & (high > .08)
    outside = usable & ((low > .05) | (high < -.05))
    a, b, cos, _ = shape_test(x, seed, hole, step)
    ok = np.isfinite(x).all() and (x >= 0).all() and (x[..., 2] > 0).all()
    tests = [(not ok or x[~hole].tobytes() != source[~hole].tobytes(), "invalid or modified anchors"),
             (not converged, "iteration limit or non-convergence"),
             (a < .65 or b > 1.4 or cos < .35, "distortion or fold"),
             (min(clear[hole].mean(), clear[ring].mean()) < .8, "weak or conflicting adjacent turns"),
             (outside[hole].mean() > .01, "possible crossing")]
    return "; ".join(label for bad, label in tests if bad) or ("guide crossing" if crossed else "")


def ct_grid(base, factor):
    sizes = tuple(8*(n-1)+1 for n in base.shape[:2])
    zoom = np.divide(sizes, base.shape[:2])
    sites = np.stack([ndimage.zoom(plane / factor, zoom, order=3, mode="nearest")
                      for plane in np.moveaxis(base, -1, 0)], -1)
    points = sites.reshape(-1, 3)[:, ::-1]
    lo = np.floor(points - 6).astype(int) // 128
    hi = (np.floor(points + 6).astype(int) + 1) // 128
    chunks = set()
    for bits in product((0, 1), repeat=3):
        z, y, x = np.where(bits, hi, lo).T
        for code in np.unique(z * 1000000 + y * 1000 + x).tolist():
            chunks.add((code // 1000000, code // 1000 % 1000, code % 1000))
    return sites, chunks


class Footprint:
    """Count actual trilinear stencils in the CT chunks present in both caches."""
    def __init__(self, shared):
        self.data = {k: np.zeros((128,)*3, dtype="u1") for k in shared}
        self.visited = {1: set(), 2: set(), 4: set()}
        self.frames = {}

    def add(self, blocks, start, indices, flag, frame):
        for k in (blocks if frame else self.data.keys() & blocks):
            offset = (np.array(k) - start) * 128
            sub = tuple(slice(i, i+128) for i in offset)
            local = indices[sub]
            if local.any():
                if k in self.data:
                    self.data[k][local] |= flag
                    self.visited[flag].add(k)
                if frame:
                    packed = np.packbits(local)
                    users = self.frames.setdefault(k, {})
                    if frame in users:
                        users[frame] |= packed
                    else:
                        users[frame] = packed

    def report(self, sc):
        old, other, fresh = (self.visited[k] for k in (1, 2, 4))
        print(sc, "shared sampled chunks (tuning/fresh, other screening/fresh)",
              len(old & fresh), len(other & fresh), "shared stencil voxels",
              *(sum(int(((v & bits) == bits).sum()) for v in self.data.values()) for bits in (5, 6)))
        shared, voxels = 0, 0
        for users in self.frames.values():
            if len(users) < 2:
                continue
            shared += 1
            seen = np.zeros(128**3 // 8, dtype="u1")
            repeated = seen.copy()
            for packed in users.values():
                repeated |= seen & packed
                seen |= packed
            voxels += int(np.unpackbits(repeated).sum())
        print(sc, "shared across distinct fresh windows: sampled chunks / stencil voxels", shared, voxels)


def profiles(root, sites, chunks, footprint, flag, frame=None):
    """Read raw blocks into a local ZYX box and gather the eight corners directly."""
    start = np.min(list(chunks), axis=0)
    size = (np.max(list(chunks), axis=0) - start + 1) * 128
    if np.prod(size) > 850_000_000:
        raise ValueError("CT bounding box too large")
    block = np.empty(size, dtype=np.uint8)
    track = np.zeros(size, bool) if frame or footprint.data.keys() & chunks else None
    populated = np.zeros(size // 128, bool)
    for key in chunks:
        pos = np.array(key) - start
        sub = tuple(slice(128*t, 128*t+128) for t in pos)
        block[sub] = np.fromfile(root.joinpath(*map(str, key)), np.uint8).reshape((128,)*3)
        populated[tuple(pos)] = True
    n = normal(sites)
    samples = []
    for d in np.arange(-6, 7, dtype=float):
        p = (sites + d*n)[..., ::-1] - (start*128)
        floor = np.floor(p).astype(int)
        if (floor < 0).any() or (floor+1 >= size).any():
            raise ValueError("CT outside available box")
        frac = p - floor
        total = np.zeros(p.shape[:2])
        for bits in product((0, 1), repeat=3):
            idx = floor + bits
            loc = tuple(np.moveaxis(idx, -1, 0))
            if not populated[tuple(i // 128 for i in loc)].all():
                raise ValueError("CT interpolation lacks a corner")
            if track is not None:
                track[loc] = True
            total += block[loc] * np.where(bits, frac, 1-frac).prod(-1)
        samples.append(total.astype("f4"))
    if track is not None:
        footprint.add(chunks, start, track, flag, frame)
    return np.stack(samples, -1).astype(float)


@lru_cache(maxsize=5)
def edge_operators(shape):
    def first_order(n):
        distance = abs(np.arange(8*(n-1)+1)[:, None] / 8 - np.arange(n))
        return sparse.csr_matrix(np.maximum(1-distance, 0))
    a, b = map(first_order, shape)
    m = sparse.kron(a, b, format="csr")
    axes = []
    ids = np.arange(m.shape[0]).reshape(a.shape[0], b.shape[0])
    for axis in (0, 1):
        i = np.take(ids, np.arange(ids.shape[axis]-1), axis=axis).ravel()
        axes.append(m[i + (b.shape[0] if axis == 0 else 1)] - m[i])
    return axes


def correction(base, hole, sites, raw, factor, fresh, strict=False):
    # Directly convolve the 13 depth samples with a truncated 7-point kernel.
    kernel = np.exp(-.5*(np.arange(-3, 4)/.85)**2)
    padded = np.pad(raw, ((0, 0), (0, 0), (3, 3)), mode="edge")
    f = np.lib.stride_tricks.sliding_window_view(padded, 7, axis=2) @ (kernel/kernel.sum())
    slope = (f[..., 2:]-f[..., :-2]) / 2
    weights = np.exp(-.5*(np.arange(-5, 6)/2.65)**2)
    valid = (f > .5).all(-1)
    positive = (raw > 0).all(-1)
    if strict:
        valid &= (raw > .5).all(-1)
    active = hole.ravel()
    soft, bend, amount = (.005, .15, .5) if fresh else (.025, .055, 1.)
    matrix = bend * stiffness(hole.shape)[active][:, active].toarray() + np.eye(hole.sum())*soft
    rhs = np.zeros(hole.sum())
    equations = []
    touches_zero = 0
    for axis, op in enumerate(edge_operators(hole.shape)):
        begin, end = (np.take(slope, np.arange(slope.shape[axis]-1)+k, axis=axis) for k in (0, 1))
        d = (begin+end)*.5
        diff = np.diff(f[..., 1:-1], axis=axis)
        def both(mask):
            along = np.moveaxis(mask, axis, 0)
            return np.moveaxis(along[1:] & along[:-1], 0, axis)
        supported = both(valid)
        lhs = (d*d*weights).sum(-1) * supported
        r = -(d*diff*weights).sum(-1) * supported
        a = op[:, active].tocsr()
        good = a.getnnz(1) > 0
        touches_zero += int((good & supported.ravel() & ~both(positive).ravel()).sum())
        equations.append((a[good], lhs.ravel()[good], r.ravel()[good]))
    all_weights = np.concatenate([e[1] for e in equations])
    scale = max(1., all_weights.mean())
    passed = int((all_weights > 1).sum())
    report = dict(edges=len(all_weights), gradient_edges=passed, evidence_scale=scale,
                  cap_voxels=5., status="no signal", max_shift=0.)
    if passed < .3*len(all_weights):
        return base.copy(), report, touches_zero
    for a, w, b in equations:
        divisor = np.maximum(scale, w/4)
        matrix += (a.T @ a.multiply((w/divisor)[:, None])).toarray()
        rhs += a.T @ (b/divisor)
    u = linalg.solve(matrix, rhs, assume_a="pos")
    residual = length(matrix @ u - rhs) / max(1., length(rhs))
    shift = 5*np.tanh(u/5)
    step = base.copy()
    step[hole] = base[hole] + (factor*shift)[:, None] * normal(sites)[::8, ::8][hole]
    out = base + (step-base)*amount
    report.update(status="proposed", max_shift=abs(shift).max(), mean_shift=abs(shift).mean(),
                  residual=residual)
    if fresh:
        report["actual_max_voxels"] = length(out[hole]-base[hole]).max()/factor
    return out, report, touches_zero
