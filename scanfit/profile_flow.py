"""Use the local brightness-constancy relation to continue fibre orientation.

The input is an already filled geometric candidate, no reference or labels.
The scalar correction field is measured in *scan-level* voxels.
"""
from __future__ import annotations

from functools import lru_cache
import numpy as np
from scipy import ndimage as ndi
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve

from solver import normals, system
from ct import grid


@lru_cache(maxsize=4)
def sampling_matrix(shape, ratio):
    """Bilinear weights from coarse sites to subpixel positions in the chart."""
    rows, cols = shape
    a, b = np.mgrid[:(rows-1)*ratio+1, :(cols-1)*ratio+1].reshape(2, -1)
    r = np.minimum(rows-2, a//ratio)
    c = np.minimum(cols-2, b//ratio)
    u, v = a/ratio-r, b/ratio-c
    base = r*cols + c
    mat = sp.csr_matrix((np.concatenate([(1-u)*(1-v), (1-u)*v, u*(1-v), u*v]),
                         (np.tile(np.arange(a.size), 4),
                          np.concatenate([base, base+1, base+cols, base+cols+1]))),
                        shape=(a.size, rows*cols))
    mat.eliminate_zeros()
    index = np.arange(a.size).reshape((rows-1)*ratio+1, (cols-1)*ratio+1)
    return tuple(mat[p[1:].ravel()] - mat[p[:-1].ravel()] for p in (index, index.T))


def evidence(p, d, width=2.65):
    """Eliminate photometric residuals, leaving one weight and RHS per edge."""
    filt = ndi.gaussian_filter1d(p, .85, axis=-1, mode="nearest")
    weight = np.exp(-.5 * (d[1:-1] / width)**2)
    pairs = []
    # A change in the surface height advances the corresponding depth sample.
    for values in [filt, filt.transpose(1, 0, 2)]:
        delta = values[1:, :, 1:-1] - values[:-1, :, 1:-1]
        mid = .5 * (values[1:] + values[:-1])
        slope = .5 * (mid[..., 2:] - mid[..., :-2])
        # Heuristic on smoothed intensities. An isolated raw zero can still
        # contribute. This test never replaces a missing chunk with zero.
        supported = ((values[1:] > .5) & (values[:-1] > .5)).all(axis=-1)
        w = np.sum(weight * slope**2, axis=-1) * supported
        b = -np.sum(weight * slope * delta, axis=-1) * supported
        pairs.append((w.ravel(), b.ravel()))
    return pairs


def refine(proposal, missing, sample, *, factor=1, ratio=8, penalty=.025, bend=.055, gain=1.):
    if (proposal.ndim != 3 or proposal.shape[-1] != 3 or missing.shape != proposal.shape[:2]
            or proposal.dtype != np.float32 or missing.dtype != bool or not missing.any()
            or missing.all() or not np.isfinite(proposal).all() or np.any(proposal < 0)
            or proposal.shape[0] > 48 or proposal.shape[1] > 48 or min(missing.shape) < 9):
        raise ValueError("Use one finite, filled 9–48 site float32 chart and its binary hole mask")
    if factor not in (1, 2, 4) or ratio not in (4, 6, 8, 10, 12):
        raise ValueError("Unsupported scan or evaluation spacing")
    if not (np.isfinite([penalty, bend, gain]).all() and penalty > 0 and bend >= 0 and gain > 0):
        raise ValueError("Invalid CT regularisation or step")
    sites, _ = grid(proposal/factor, ratio)
    n = normals(sites)
    depths = np.arange(-6, 7, dtype=float)
    profiles = np.stack([sample(sites + z*n) for z in depths], axis=-1)
    if (profiles.shape != sites.shape[:2] + (len(depths),) or not np.isfinite(profiles).all()
            or profiles.min() < 0 or profiles.max() > 255):
        raise ValueError("Expected a finite 8-bit CT sample at every requested site")
    pairs = evidence(profiles.astype(float), depths)
    edges = sampling_matrix(missing.shape, ratio)
    # Unknowns are only the hole sites. Collar values have no variables.
    lhs = sp.eye(int(missing.sum()), format="csr") * penalty + bend * system(missing).stiffness
    rhs = np.zeros(int(missing.sum()))
    observed = 0
    total = 0
    strength = []
    for mat, (w, b) in zip(edges, pairs):
        a = mat[:, missing.ravel()]
        touches = np.diff(a.indptr) > 0
        strength.append(w[touches])
        total += int(touches.sum())
        observed += int(np.count_nonzero(touches & (w > 1.)))
    scale = max(float(np.mean(np.concatenate(strength))), 1.)
    log = dict(edges=total, gradient_edges=observed, evidence_scale=scale, cap_voxels=5.)
    if observed < .3*total:
        return proposal.copy(), {**log, "status": "no signal", "max_shift": 0.}
    for mat, (w, b) in zip(edges, pairs):
        a = mat[:, missing.ravel()]
        # Limit the influence of very bright inclusions and fractured edges.
        robust = 1. / np.maximum(scale, .25*w)
        lhs = lhs + a.T @ sp.diags(w*robust) @ a
        rhs += a.T @ (b*robust)
    u = spsolve(lhs.tocsc(), rhs)
    if not np.isfinite(u).all():
        raise ValueError("Singular direction field")
    residual = np.linalg.norm(lhs @ u - rhs) / max(1., np.linalg.norm(rhs))
    if residual > 1e-7:
        raise ArithmeticError("CT solve residual above tolerance")
    shift = 5. * np.tanh(gain*u / 5.)
    out = proposal.copy()
    out[missing] = proposal[missing] + shift[:, None] * factor * n[::ratio, ::ratio][missing]
    return out, {**log, "status": "proposed", "max_shift": float(np.max(abs(shift))),
                 "mean_shift": float(np.mean(abs(shift))), "residual": float(residual)}


def locked(proposal, missing, sample, factor):
    """The single half-step used in both follow-ups and the optional export.

    Round the full correction to float32 *before* interpolating back to half.
    Work on the missing sites only to preserve even a negative-zero anchor.
    """
    full, report = refine(proposal, missing, sample, factor=factor, ratio=8, penalty=.005, bend=.15)
    shifted = proposal.copy()
    shifted[missing] += (full[missing] - proposal[missing]) * .5
    if not np.array_equal(shifted[~missing].view("u4"), proposal[~missing].view("u4")):
        raise ValueError("Changed known positions")
    report["actual_max_voxels"] = float(np.linalg.norm(shifted[missing]-proposal[missing],
                                                       axis=-1).max()/factor)
    if not np.isfinite(shifted).all() or report["actual_max_voxels"] > 2.51:
        raise ValueError("Unexpected displacement")
    return shifted, report
