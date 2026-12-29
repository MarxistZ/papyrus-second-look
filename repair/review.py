"""Conditions for offering a candidate for human review, never for auto-accept."""
import numpy as np

from mesh import valid
from solver import bracket, dot, normals, patch_start, unit


def geometry(x, reference, m, step):
    """Every changed edge, and both triangulations of every touched quad."""
    touched = m[1:, 1:] | m[:-1, 1:] | m[1:, :-1] | m[:-1, :-1]
    refn = normals(reference)
    n = unit(refn[1:, 1:] + refn[:-1, 1:] + refn[1:, :-1] + refn[:-1, :-1])[touched]
    a, b, c, d = [p[touched] for p in (x[:-1, :-1], x[1:, :-1], x[1:, 1:], x[:-1, 1:])]
    cos = np.stack([dot(unit(np.cross(u, v)), n) for u, v in (
        (b - a, d - a), (c - b, a - b), (d - c, b - c), (a - d, c - d))])
    distances = []
    for axis in (0, 1):
        s = np.swapaxes(m, 0, axis)
        edges = np.diff(np.swapaxes(x, 0, axis), axis=0)
        distances.append(np.linalg.norm(edges[s[1:] | s[:-1]], axis=-1) / step)
    ratio = np.concatenate(distances)
    return {"min_edge": float(ratio.min()), "max_edge": float(ratio.max()),
            "min_cos": float(cos.min()), "reversals": int(np.sum(cos <= 0))}


def review(source, result, m, step, guides, info):
    seed = patch_start(source, m, step)
    checks = geometry(result, seed, m, step)
    _, lo, hi, qa, qb, width, ring = bracket(result / step, m, guides)
    supported = (qa * qb > .4) & (width > .25) & (width < 5 * info["pitch_scale"])
    between = supported & (lo < -.08) & (hi > .08)
    checks.update({"bracket_rim": float(between[ring].mean()),
                   "bracket_fill": float(between[m].mean()),
                   "outside": float((supported & ((lo > .05) | (hi < -.05)))[m].mean())})
    reasons = []
    if not valid(result).all() or not np.array_equal(result[~m], source[~m]):
        reasons.append("invalid or modified anchors")
    if not info["guided_ok"]:
        reasons.append("iteration limit or non-convergence")
    if checks["min_edge"] < .65 or checks["max_edge"] > 1.40 or checks["min_cos"] < .35:
        reasons.append("distortion or fold")
    if checks["bracket_rim"] < .8 or checks["bracket_fill"] < .8:
        reasons.append("weak or conflicting adjacent turns")
    if checks["outside"] > .01:
        reasons.append("possible crossing")
    checks["hold"] = "; ".join(reasons)
    return checks
