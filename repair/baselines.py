"""Independent geometric comparators; no VC3D binaries or upstream source needed."""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from solver import dot, system


def energy(points, unknown, variables, pitch=1.):
    """Half squared spacing-ratio and turn-cosine residuals on the measured grid."""
    points[unknown] = variables.reshape(-1, 3)
    gradient = np.zeros_like(points)
    loss = 0.
    for axis in (0, 1):
        x = np.swapaxes(points, 0, axis)
        g = np.swapaxes(gradient, 0, axis)
        edges = np.diff(x, axis=0)
        length = np.sqrt(np.maximum(dot(edges, edges), 1e-24))
        dirs = edges / length[..., None]
        compressed = length < pitch
        ratio = np.where(compressed, pitch / length, length / pitch)
        loss += .5 * np.sum((ratio - 1) ** 2)
        de = dirs * ((ratio - 1) * np.where(compressed, -ratio / length, 1 / pitch))[..., None]
        cosine = dot(dirs[1:], dirs[:-1])
        turn = cosine - 1
        loss += .5 * np.sum(turn ** 2)
        de[1:] += (dirs[:-1] - cosine[..., None] * dirs[1:]) * (turn / length[1:])[..., None]
        de[:-1] += (dirs[1:] - cosine[..., None] * dirs[:-1]) * (turn / length[:-1])[..., None]
        g[1:] += de
        g[:-1] -= de
    return loss, gradient[unknown].ravel()


def vc_objective(source, m, step, maxiter=2000):
    """Spacing/collinearity objective from VC3D InpaintSurface.cpp.

    Same two-ring window and 4-neighbour harmonic start; L-BFGS for the
    nonlinear minimum instead of Ceres. The native tool skips open boundaries.
    """
    coords = np.stack(np.nonzero(m), axis=1)
    sl = tuple(slice(max(0, int(v) - 2), int(w) + 3) for v, w in zip(coords.min(0), coords.max(0)))
    hole = m[sl]
    a = source[sl].astype(float) / step
    known = ~hole
    anchor = a[known][0].copy()
    a -= anchor
    lengths = []
    for axis in (0, 1):
        v = np.swapaxes(known, 0, axis)
        edge = np.diff(np.swapaxes(a, 0, axis), axis=0)
        lengths.extend(np.linalg.norm(edge[v[1:] & v[:-1]], axis=1))
    mid = len(lengths) // 2
    pitch = np.partition(lengths, mid)[mid]
    a = system(hole).solve(a, heat=True)
    fit = minimize(lambda u: energy(a, hole, u, pitch), a[hole].ravel(), method="L-BFGS-B",
                   jac=True, options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-7})
    result = source.astype(float)
    result[sl][hole] = (fit.x.reshape(-1, 3) + anchor) * step
    return result, int(fit.nit), bool(fit.success)


def hermite(x, m):
    """Average cubic Hermite interpolants across available row/column gaps."""
    s = x.astype(float)
    y = np.zeros_like(s)
    wt = np.zeros(m.shape)
    for axis in (0, 1):
        a, u, ans, w = [np.swapaxes(obj, 0, axis) for obj in (s, m, y, wt)]
        for i in np.flatnonzero(u.any(axis=1)):
            edges = np.flatnonzero(np.diff(np.r_[False, u[i], False]))
            for l, r in edges.reshape(-1, 2):
                if l < 2 or r + 1 >= a.shape[1] or u[i, l-2] or u[i, r+1]:
                    continue
                dist = r - l + 1
                t = np.arange(1, dist)[:, None] / dist
                p, q = a[i, l-1], a[i, r]
                d1, d2 = p - a[i, l-2], a[i, r+1] - q
                curve = (p + (q - p) * (t*t*(3 - 2*t))
                         + dist*t*(1-t) * ((1-t)*d1 - t*d2))
                weight = (1 / (dist * t * (1-t))) ** 2
                ans[i, l:r] += curve * weight
                w[i, l:r] += weight[:, 0]
    if (wt[m] == 0).any():
        raise ValueError("Hermite needs a measured chord through each missing vertex")
    s[m] = y[m] / wt[m, None]
    return s
