"""Reproduce the three development conflict windows used in the CT figures."""
import argparse
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from mesh import valid
from regions import NATURAL
from sampling import load_triplet
from solver import normals


def conflicts(x, step, guides):
    measured = valid(x)
    n = normals(x)[measured]
    points = (x/step)[measured]
    projections = []
    for guide in guides:
        distance, _ = guide.tree.query(points)
        z, q = guide.project(points, n)
        projections.append((z, q * np.clip((7-distance)/2, 0, 1)))
    (a, qa), (b, qb) = projections
    if np.median(a-b) > 0:
        a, b, qa, qb = b, a, qb, qa
    hit = np.zeros_like(measured)
    hit[measured] = ((a > .04) | (b < -.04)) & (qa*qb > .5) & (b-a > .4) & (b-a < 4.)
    hit &= ndi.binary_erosion(measured, iterations=6)
    labels, _ = ndi.label(ndi.binary_dilation(hit, iterations=2))
    result = []
    for k, (rows, cols) in enumerate(ndi.find_objects(labels), 1):
        count = int(np.sum(hit & (labels == k)))
        if count < 2 or rows.start < 5 or cols.start < 5:
            continue
        y, c = rows.start - 5, cols.start - 5
        frame = measured[y:rows.stop+5, c:cols.stop+5]
        h, w = frame.shape
        if frame.all() and (h-8)*(w-8) <= 2000:
            result.append((count, (y, c, h, w)))
    return sorted(result, key=lambda it: it[0], reverse=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    args = parser.parse_args()
    selected = []
    for turn, count in ((36, 1), (48, 2)):
        x, step, gs = load_triplet(args.cache, "PHerc0139", turn)
        ranked = conflicts(x, step, gs)
        print(turn, len(ranked), ranked[:count])
        selected.extend((turn, box) for _, box in ranked[:count])
    if selected != NATURAL:
        raise ValueError("The selected regions changed")
