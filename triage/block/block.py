"""A one-block check for geometry-only proposals. Lower ranks warrant a look."""
from __future__ import annotations

from itertools import product

import numpy as np
from scipy.stats import rankdata


def choose(xyz, factor):
    """Select the block covering the most complete 3x3x3 neighbourhoods."""
    if (factor not in (1, 4) or xyz.ndim != 2 or xyz.shape[1] != 3 or
            not np.isfinite(xyz).all() or np.any(xyz < 0)):
        raise ValueError("Use a valid XYZ proposal in native voxels")
    zyx = np.floor(xyz[:, ::-1].astype(float) / factor + .5).astype(np.int64)
    local = zyx % 128
    usable = ((local > 0) & (local < 127)).all(1)
    if not usable.any():
        return None, local[:0]
    keys, counts = np.unique(zyx[usable]//128, axis=0, return_counts=True)
    key = keys[counts.argmax()]
    return tuple(map(int, key)), local[usable & (zyx//128 == key).all(1)]


def support(block, sites):
    """Lower quartile of intensity midranks among nonzero voxels in this block."""
    if (block.dtype != np.uint8 or block.shape != (128,)*3 or sites.ndim != 2 or
            sites.shape[1] != 3 or sites.dtype.kind not in "iu" or
            np.any(sites < 1) or np.any(sites > 126)):
        raise ValueError("Expected a 128-cube and interior ZYX coordinates")
    hist = np.bincount(block.ravel(), minlength=256)
    hist[0] = 0
    if len(sites) < 4 or not hist.sum():
        return None
    ranks = (np.cumsum(hist) - .5*hist)/hist.sum()
    offsets = np.array(list(product((-1, 0, 1), repeat=3)))
    values = block[tuple(np.moveaxis(sites[:, None] + offsets, -1, 0))]
    medians = np.partition(values, 13, axis=1)[:, 13]
    return float(np.quantile(ranks[medians], .25, method="linear"))


def orders(rows):
    """Order within one scroll only. Rows must already be eligible for review."""
    cue = rankdata([-1 if r["support"] is None else r["support"] for r in rows])
    model = rankdata([-r["learned"] for r in rows])
    iterations = rankdata([-r["iterations"] for r in rows])
    for name, values in (("iterations", iterations), ("model", model), ("block", cue),
                         ("combined", .5*(cue+model))):
        order = sorted(range(len(rows)), key=lambda i: (values[i], rows[i]["case"]))
        for pos, i in enumerate(order, 1):
            rows[i][name+"_rank"] = pos
