"""Supplement: test PHerc1667 at its original TIFXYZ pitch on new sites."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from benchmark import scores, write_csv
from download import SCANS, folder
from mesh import read, valid
from review import review
from sampling import Case, sample
from solver import Guide, estimate


def native_cases(x, turn, step, scroll):
    """Each evaluation window is outside the previous 75 windows plus a collar."""
    available = valid(x)
    for old in sample(x[::3, ::3], step*3, scroll, turn, 75):
        h, w = old.missing.shape
        y, c = old.row*3, old.col*3
        available[max(0, y-3):y+h*3+3, max(0, c-3):c+w*3+3] = False
    rng = np.random.default_rng(51509 + turn)
    # 39 missing vertices * 47.98 microns = 1.87 mm nominal width.
    m = np.pad(np.ones((39, 39), bool), 4)
    h, w = m.shape
    candidates = ndi.minimum_filter(available.astype(np.uint8), (h, w), mode="constant") > 0
    yx = np.column_stack(np.nonzero(candidates)) - (h//2, w//2)
    used = 0
    for j in rng.permutation(len(yx)):
        y, c = yx[j]
        region = np.s_[y:y+h, c:c+w]
        if not available[region].all():
            continue
        available[region] = False
        yield Case(scroll, turn, used, "native39", int(y), int(c), 1, step, x[region].copy(), m)
        used += 1
        if used == 25:
            return
    raise RuntimeError("Insufficient native windows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    scroll = "PHerc1667"
    rows = []
    for turn in SCANS[scroll]["test"]:
        x, meta = read(folder(args.cache, scroll, turn))
        step = 1/meta["scale"][0]
        guides = [Guide(read(folder(args.cache, scroll, w))[0], step) for w in (turn-1, turn+1)]
        for case in native_cases(x, turn, step, scroll):
            out, log = estimate(case.source, case.missing, step, guides, controls=True)
            log.update(review(case.source, out["guided"], case.missing, step, guides, log))
            for method, pred in out.items():
                rows.append({**scores(case, method, pred), **log})
        print(scroll, turn, len(rows), flush=True)
        del guides, x
    write_csv(args.output, rows)


if __name__ == "__main__":
    main()
