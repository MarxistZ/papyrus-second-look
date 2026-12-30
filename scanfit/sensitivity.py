"""Sensitivity screen over the already observed 12 squares and 3 panels only."""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
from evaluate import Crop, LEVEL, estimate, grid, needed, refine, scores, worklist, write_csv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new path")
    rows = []
    for c, guides in worklist(args.cache, "test"):
        base = estimate(c.source, c.missing, c.step, guides)[0]["guided"]
        factor = 2**LEVEL[c.scroll]
        cover = needed([grid(base/factor, 8)[0]], margin=6)
        crop = Crop(args.cache, c.scroll, cover)
        for pen, bend in ((.025, .055), (.12, .25), (.005, .15)):
            out, _ = refine(base, c.missing, crop.sample, factor=factor, penalty=pen, bend=bend)
            for fraction in [0., .25, .5, .75, 1.]:
                actual = base + (out-base)*fraction
                rows.append(dict(penalty=pen, bend=bend, fraction=fraction, **scores(c, "flow", actual)))
        print(c.name, flush=True)
        del crop
    write_csv(args.out, rows)
    for key in sorted(set((r["penalty"], r["bend"], r["fraction"]) for r in rows)):
        group = [r for r in rows if (r["penalty"], r["bend"], r["fraction"]) == key]
        print(key, *(round(float(np.mean([q["mean_normal_um"] for q in group if q["kind"] == kind])), 2)
                     for kind in ("square", "panel")), sum(q["over100"] for q in group))


if __name__ == "__main__":
    main()
