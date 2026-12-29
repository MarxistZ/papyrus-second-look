"""Fixed-location generator for the blinded geometry comparison."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage as ndi

from download import SCANS, folder
from mesh import read, valid
from solver import Guide

PAD = 4


@dataclass
class Case:
    scroll: str
    turn: int
    index: int
    kind: str
    row: int
    col: int
    stride: int
    step: float
    xyz: np.ndarray
    missing: np.ndarray

    @property
    def name(self):
        return f"{self.scroll}_w{self.turn:03}_{self.index:03}_{self.kind}"

    @property
    def source(self):
        masked = self.xyz.copy()
        masked[self.missing] = -1
        return masked


def shape(kind):
    # A square hole, a long strip, an irregular oblique hole, and a
    # missing edge panel with a measured collar along one side only.
    if kind == "panel":
        a = np.ones((10 + PAD, 25), dtype=bool)
        a[:PAD] = False
        return a
    h, w = {"square": (23, 23), "strip": (11, 31), "oblique": (25, 25),
            "small": (7, 7)}[kind]
    a = np.ones((h, w), dtype=bool)
    if kind == "oblique":
        y, x = np.mgrid[-12:13, -12:13]
        a = (np.abs(y - x) <= 14 + 2*np.sin((x + y)/3)) & ((y + x)**2 + .8*(y - x)**2 < 510)
    return np.pad(a, PAD)


def load_triplet(cache, scroll, turn, stride=None):
    stride = stride or SCANS[scroll]["stride"]
    guides = []
    x, meta = read(folder(cache, scroll, turn))
    step = stride / meta["scale"][0]
    target = x[::stride, ::stride].copy()
    for w in (turn - 1, turn + 1):
        guide, _ = read(folder(cache, scroll, w))
        guides.append(Guide(guide[::stride, ::stride], step))
    return target, step, guides


def sample(target, step, scroll, turn, count=100, stride=None, offset=0):
    """Try a repeatable random order, reserving the *whole* measured frame.

    The selection reads validity and location only. It does not inspect
    curvature, guide presence/ease of the case, CT, or the prediction errors.
    """
    stride = stride or SCANS[scroll]["stride"]
    seed = 20261229 + int(scroll[-4:]) * 100 + turn + offset
    rng = np.random.default_rng(seed)
    taken = np.zeros(target.shape[:2], dtype=bool)
    kinds = ("square", "strip", "oblique", "panel", "small")
    candidates = {}
    pos = {}
    v = valid(target)
    for kind in kinds:
        h, w = shape(kind).shape
        good = ndi.minimum_filter(v.astype(np.uint8), size=(h, w), mode="constant") > 0
        loc = np.column_stack(np.nonzero(good)) - [h // 2, w // 2]
        candidates[kind] = rng.permutation(loc)
        pos[kind] = 0
    for i in range(count):
        kind = kinds[i % len(kinds)]
        m = shape(kind)
        h, w = m.shape
        options = candidates[kind]
        found = False
        while pos[kind] < len(options):
            y, x = options[pos[kind]]
            pos[kind] += 1
            region = np.s_[y:y+h, x:x+w]
            if not taken[region].any():
                found = True
                break
        if not found:
            return
        taken[region] = True
        yield Case(scroll, turn, i, kind, int(y), int(x), stride, step, target[region].copy(), m)
