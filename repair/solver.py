"""Estimate a missing part of a TIFXYZ chart from two adjacent turns.

Coordinates here are in mesh steps (translate and divide by the nominal pitch).
The two guide grids need not have the sampling, extent or UV origin of the target.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy import ndimage as ndi, sparse as sp
from scipy.optimize import minimize
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from mesh import valid


def unit(x):
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1e-10)


def dot(x, y):
    return np.einsum("...j,...j->...", x, y)


def normals(x):
    du, dv = np.gradient(x, axis=(0, 1))
    return unit(np.cross(du, dv))


def operators(shape):
    """First and second finite differences, with free edges."""
    h, w = shape
    def d(n):
        return sp.diags([-1., 1.], [0, 1], shape=(n - 1, n))
    x, y = d(w), d(h)
    a, b = sp.eye(h), sp.eye(w)
    k = sp.kron
    g = sp.vstack([k(a, x), k(y, b)], format="csr")
    hess = sp.vstack([k(a, d(w - 1) @ x), k(d(h - 1) @ y, b),
                      np.sqrt(2.) * k(y, x)], format="csr")
    return g, hess


@dataclass
class System:
    missing: np.ndarray
    bend: sp.csr_matrix
    lap: sp.csr_matrix
    stiffness: sp.csr_matrix
    plate: object
    heat: object

    def solve(self, x, heat=False):
        x = np.asarray(x, float)
        m = self.missing
        op, lu = (self.lap, self.heat) if heat else (self.bend, self.plate)
        z = x.reshape((m.size, -1)).copy()
        z[m.ravel()] = 0.
        rhs = -(op @ z)[m.ravel()]
        z[m.ravel()] = lu.solve(rhs)
        return z.reshape(x.shape)


@lru_cache(maxsize=24)
def _system(shape, encoded):
    m = np.frombuffer(encoded, dtype=bool).reshape(shape)
    g, b = operators(shape)
    lap = (g.T @ g).tocsr()
    bend = (b.T @ b).tocsr()
    f = m.ravel()
    stiffness = bend[f][:, f]
    return System(m, bend, lap, stiffness, splu(stiffness.tocsc()), splu(lap[f][:, f].tocsc()))


def system(missing):
    return _system(missing.shape, missing.astype(bool).tobytes())


class Guide:
    """Tangent planes at valid, interior vertices of an adjacent turn."""

    def __init__(self, xyz, step):
        v = valid(xyz)
        full = ndi.binary_erosion(v)
        self.points = xyz[full].astype(np.float64) / step
        rows, cols = np.nonzero(full)
        if len(rows) < 4:
            raise ValueError("Guide has no usable interior")
        a = xyz[rows + 1, cols] - xyz[rows - 1, cols]
        b = xyz[rows, cols + 1] - xyz[rows, cols - 1]
        self.n = unit(np.cross(a, b)).astype(float)
        self.tree = cKDTree(self.points)

    def project(self, xyz, n):
        # Nearest sample plus first-order height change along its tangent.
        dist, i = self.tree.query(xyz)
        a = self.points[i] - xyz
        normal = self.n[i]
        cos = dot(n, normal)
        height = dot(a, normal)
        z = height * np.sign(cos) / np.maximum(abs(cos), .7)
        tangent = np.linalg.norm(a - height[..., None] * normal, axis=-1)
        q = np.clip((abs(cos) - .3) / .6, 0, 1) * np.clip((1.7 - tangent) / .9, 0, 1)
        return z, q * np.clip((20 - dist) / 6, 0, 1)


def patch_start(source, missing, step):
    """Mask first, convert to local coordinates and initialize a thin plate."""
    outside = source[~missing]
    if not valid(outside).all() or len(outside) < 3:
        raise ValueError("Need a valid measured frame")
    anchor = outside[0].astype(float) / step
    x = np.zeros(source.shape, dtype=float)
    x[~missing] = outside.astype(float) / step - anchor
    return system(missing).solve(x) + anchor


def bracket(seed, missing, guides):
    """Estimate normal-ray constraints at the seed, including the measured rim."""
    normal = normals(seed)
    a, b = [g.project(seed, normal) for g in guides]
    ring = ndi.binary_dilation(missing, iterations=3) & ~missing
    if np.median((a[0] - b[0])[ring]) > 0:
        a, b = b, a
    low, high = a[0], b[0]
    width = high - low
    return normal, low, high, a[1], b[1], width, ring


def local_metric(seed, missing):
    """Harmonic continuation of four measured length fields, including shear."""
    result = []
    for i, j, weight in (
        (np.s_[:-1, :], np.s_[1:, :], 1.),
        (np.s_[:, :-1], np.s_[:, 1:], 1.),
        (np.s_[1:, 1:], np.s_[:-1, :-1], .5),
        (np.s_[1:, :-1], np.s_[:-1, 1:], .5),
    ):
        lengths = np.linalg.norm(seed[i] - seed[j], axis=-1)
        unknown = missing[i] | missing[j]
        if unknown.all():
            raise ValueError("Insufficient observed edges")
        median = np.median(lengths[~unknown])
        if median < .4 or median > 2.5:
            raise ValueError("Inconsistent spacing; check TIFXYZ scale")
        field = np.clip(lengths, .9 * median, 1.1 * median)
        result.append((i, j, system(unknown).solve(field, heat=True), weight))
    return result


def elastic_fit(seed, missing, n, target, weight, metric, strength=45.):
    """First fit a scalar normal displacement; then relax all three coordinates."""
    sys = system(missing)
    a = weight[missing]
    d = target[missing]
    h = n[missing]
    normal_fit = sp.linalg.spsolve(sys.stiffness + sp.diags(a), a * d)
    base = seed[missing] + normal_fit[:, None] * h
    point = seed.copy()
    # Center the point cloud for more stable finite differences and stopping.
    origin = point[0, 0].copy()
    point -= origin
    fixed = seed[missing] - origin
    base -= origin

    def fg(variables):
        u = variables.reshape(-1, 3)
        point[missing] = u
        g = .8 * (sys.bend @ point.reshape(-1, 3)).reshape(point.shape)
        f = dot(point, g).sum()
        diff = dot(u - fixed, h) - d
        f += (a * diff**2).sum() + .01 * np.sum((u - base)**2)
        g[missing] += (a * diff)[:, None] * h + .01 * (u - base)
        for i, j, desired, factor in metric:
            v = point[i] - point[j]
            length = np.sqrt(np.maximum(dot(v, v), 1e-20))
            c = strength * factor
            f += c * np.sum((length - desired)**2)
            de = c * v * (1. - desired / length)[..., None]
            g[i] += de
            g[j] -= de
        return .5 * f, g[missing].ravel()

    fit = minimize(fg, base.ravel(), method="L-BFGS-B", jac=True,
                   options={"maxiter": 2000, "gtol": 1e-6, "ftol": 1e-10})
    if not np.isfinite(fit.fun):
        raise ArithmeticError("Non-finite fit")
    out = seed.copy()
    out[missing] = fit.x.reshape(-1, 3) + origin
    return out, int(fit.nit), bool(fit.success)


def evidence(seed, missing, guides):
    """Transport the rim's inter-wrap asymmetry into the hole."""
    n, lo, hi, qa, qb, width, ring = bracket(seed, missing, guides)
    observed = np.r_[-lo[ring & (qa > .5)], hi[ring & (qb > .5)]]
    scale = float(np.clip(np.median(observed), 1., 4.)) if len(observed) else 1.
    z = .5 * (lo + hi)
    w = width / scale
    q = qa * qb * np.clip((w - .10) / .55, 0, 1) * np.clip((6 - w) / 2, 0, 1)
    q *= np.clip((6. - abs(z) / scale) / 2., 0, 1)
    # The same asymmetry seen at the edge would bias a simple midpoint.
    # Continue its *signed* value, measured relative to the clamped plate.
    bias = system(missing).solve(np.clip(z, -scale, scale) * q, heat=True)
    wt = .20 * q / (np.maximum(w / 1.6, 1.)**2 * scale**4)
    return n, z, bias, wt, q, ring, scale


def estimate(source, missing, step, guides, controls=False):
    """Return full local ROI predictions, preserving every unmasked float32."""
    seed = patch_start(source, missing, step)
    n, z, bias, weight, q, ring, scale = evidence(seed, missing, guides)
    metric = local_metric(seed, missing)
    results = {}
    logs = {"pitch_scale": scale, "guide_support": float(np.mean(q[missing] > .25)),
            "rim_support": float(np.mean(q[ring] > .25))}

    def save(name, xyz):
        out = np.array(source, dtype=np.float32, copy=True)
        out[missing] = xyz[missing] * step
        results[name] = out

    def fit(name, d, w):
        xyz, nit, ok = elastic_fit(seed, missing, n, d, w, metric)
        logs[name + "_nit"] = nit
        logs[name + "_ok"] = ok
        save(name, xyz)

    fit("guided", z - bias, weight)
    if controls:
        save("plate", seed)
        save("midpoint", seed + np.where(q > .25, z, 0.)[..., None] * n)
        save("offset", seed + (q * (z - bias))[..., None] * n)
        fit("elastic", np.zeros_like(z), np.zeros_like(weight))
        fit("mid_elastic", z, weight)
    return results, logs
