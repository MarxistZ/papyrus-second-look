"""Post hoc safety check: compare a panel with the *same* intact chart in 3D."""
from __future__ import annotations

import numpy as np

from crossings import GuideFaces, count_crossings, quads, through
from ct import LEVEL
from download import SCANS
from mesh import valid
from solver import dot


def triangle_distance(points, triangles):
    """Euclidean point-to-triangle distances, including segment and vertex minima."""
    p = points[:, None, :]
    a, b, c = np.moveaxis(triangles, 1, 0)
    n = np.cross(b-a, c-a)
    n2 = dot(n, n)
    interior = np.broadcast_to(n2 > 1e-20, (len(points), len(n))).copy()
    best = np.full(interior.shape, np.inf)
    for u, v in ((a, b), (b, c), (c, a)):
        edge, delta = v-u, p-u
        interior &= dot(np.cross(edge, delta), n) >= 0
        t = np.clip(dot(edge, delta)/np.maximum(1e-20, dot(edge, edge)), 0., 1.)
        diff = delta - t[..., None]*edge
        best = np.minimum(best, dot(diff, diff))
    plane = dot(p-a, n)**2 / np.maximum(n2, 1e-20)
    return np.sqrt(np.where(interior, np.minimum(plane, best), best))


def near_surface(faces, points, radius):
    """Search both triangulations. Face-centre balls bound the search exactly."""
    hits = faces.index.query_ball_point(points, radius + faces.radius + 1e-6)
    idx = faces.common[np.unique(np.concatenate(hits).astype(int))]
    idx = np.r_[idx, faces.extra]
    best = np.full(len(points), np.inf)
    for i in range(0, len(idx), 128):
        q = faces.faces[idx[i:i+128]].astype(float)
        for tri in ((0, 1, 2), (0, 2, 3), (0, 1, 3), (1, 2, 3)):
            best = np.minimum(best, triangle_distance(points, q[:, tri]).min(axis=1))
    return np.where(best <= radius, best, np.inf)


def audit_target(trial, faces):
    """Do not mistake an empty UV slot for previously untraced papyrus."""
    w = trial.window
    pitch = SCANS[w.scroll]["pitch_um"]
    factor = 2**LEVEL[w.scroll]
    # Every complete, pre-existing native quad in the target, including those
    # far away in UV. Shared endpoints are not strict triangle crossings.
    step = faces.step
    report = dict(case=w.name, native_target_quads=len(faces.faces),
                  ct_voxel_um=factor*pitch, threshold_um=step*pitch/2)
    for stage, xyz in trial.surfaces.items():
        crossed = count_crossings(xyz, trial.mask, [faces])
        d = near_surface(faces, xyz[trial.mask].astype(float), 2*step)
        report[stage] = dict(**crossed, min_distance_um=float(d.min()*pitch) if np.isfinite(d.min()) else None,
                             within_one_ct_voxel=int((d < factor).sum()),
                             within_half_native_step=int((d < .5*step).sum()))
    report["target_crossing"] = any(report[k]["cross_any"] for k in trial.surfaces)
    report["near_target"] = any(report[k]["within_one_ct_voxel"] for k in trial.surfaces)
    return report


def screen_target(batch, xyz, step):
    """Add a conservative veto. Retain every earlier rejection and all diagnostics."""
    try:
        faces = GuideFaces(xyz, step)
    except ValueError as exc:
        for trial in batch:
            trial.record["target_hold"] = "unchecked target: " + str(exc)
        return
    for trial in batch:
        row = trial.record
        try:
            report = audit_target(trial, faces)
        except ValueError as exc:
            row["target_hold"] = "unchecked target: " + str(exc)
            continue
        row["target_quads"] = report["native_target_quads"]
        reasons = []
        for stage in trial.surfaces:
            for k, v in report[stage].items():
                if k != "quads":
                    row[f"{stage}_target_{k}"] = "" if v is None else v
            if report[stage]["cross_any"]:
                reasons.append(stage + " intersects published target")
        row["target_hold"] = "; ".join(reasons)
        row["geometry_after_target"] = row["geometry_pass"] and not report["original"]["cross_any"]
        row["ct_review"] = row["guide_ct_pass"] and not reasons


def crossing_pairs(trial, raw):
    """Recheck without the spatial index and locate the published cells in UV."""
    m = trial.mask
    changed = m[1:, 1:] | m[1:, :-1] | m[:-1, 1:] | m[:-1, :-1]
    i, j = np.nonzero(changed)
    v = valid(raw)
    good = v[1:, 1:] & v[1:, :-1] & v[:-1, 1:] & v[:-1, :-1]
    copies = (raw[:-1, :-1], raw[1:, :-1], raw[1:, 1:], raw[:-1, 1:])
    for stage, xyz in trial.surfaces.items():
        panel = quads(xyz, m).astype(float)
        keep = good.copy()
        for dim in range(3):
            axis = [part[..., dim] for part in copies]
            keep &= np.maximum.reduce(axis) > panel[..., dim].min()
            keep &= np.minimum.reduce(axis) < panel[..., dim].max()
        row, col = np.nonzero(keep)
        known = np.stack([part[keep] for part in copies], axis=1).astype(float)
        overlap = ((panel.max(1)[:, None] > known.min(1)) &
                   (panel.min(1)[:, None] < known.max(1))).all(axis=-1)
        u, v = np.nonzero(overlap)
        p, q = panel[u], known[v]
        hits = np.zeros(len(u), bool)
        triangles = ((0, 1, 2), (0, 2, 3), (0, 1, 3), (1, 2, 3))
        for a in triangles:
            for b in triangles:
                hits |= through(p[:, a], q[:, b]) | through(q[:, b], p[:, a])
        if len(np.unique(u[hits])) != trial.record[f"{stage}_target_cross_any"]:
            raise ValueError("Target crossing count changed on unindexed recheck")
        for a, b in zip(u[hits], v[hits], strict=True):
            yield dict(case=trial.window.name, stage=stage, local_row=int(i[a]), local_col=int(j[a]),
                       published_row=int(row[b]), published_col=int(col[b]))
