"""Coordinates of physical examples. No variant is picked by its improvement."""
from pathlib import Path

import numpy as np

from sampling import Case, load_triplet, sample
from download import SCANS


# Dev inspection: the first and first two large target-guide order conflicts.
# Tuples are turn number and (top, left, height, width), including a 4-node rim.
NATURAL = [(36, (195, 39, 28, 26)), (48, (182, 163, 38, 42)), (48, (92, 79, 23, 32))]


def cases(cache: Path, split):
    if split == "natural":
        for i, (turn, (row, col, h, w)) in enumerate(NATURAL):
            scroll = "PHerc0139"
            target, step, guides = load_triplet(cache, scroll, turn)
            m = np.zeros((h, w), bool)
            m[4:-4, 4:-4] = True
            yield Case(scroll, turn, i, "conflict", row, col, 1, step,
                       target[row:row+h, col:col+w].copy(), m), guides
    elif split == "test":
        # First square on each turn plus the first panel on the third turn.
        for scroll, info in SCANS.items():
            for i, turn in enumerate(info["test"]):
                target, step, guides = load_triplet(cache, scroll, turn)
                for case in sample(target, step, scroll, turn, count=4):
                    if case.index == 0 or (i == 2 and case.index == 3):
                        yield case, guides
    else:
        raise ValueError(split)
