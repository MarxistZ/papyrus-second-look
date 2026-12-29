"""Find and try every existing interior hole on the 12 full native target grids."""
import argparse
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from benchmark import write_csv
from download import SCANS, folder
from mesh import read, valid
from repair import run


def actual_holes(cache, work=None):
    rows = []
    extent = {"PHerc0139": (20974, 6621, 6621), "PHerc0172": (20820, 6700, 9100),
              "PHerc1667": (37076, 15229, 15229)}
    connectivity = np.ones((3, 3))
    for sc, desc in SCANS.items():
        for t in desc["test"]:
            target = folder(cache, sc, t)
            x, _ = read(target)
            measured = valid(x)
            holes = ndi.binary_fill_holes(measured, structure=connectivity) & ~measured
            labels, n = ndi.label(holes, connectivity)
            del x
            if not n:
                rows.append({"scroll": sc, "turn": t, "sites": 0, "status": "no interior hole"})
            for num, (r, c) in enumerate(ndi.find_objects(labels), 1):
                box = (r.start-4, c.start-4, r.stop-r.start+8, c.stop-c.start+8)
                dest = work / f"{sc}_w{t:03}_{num}.tifxyz" if work else None
                response = run(target, folder(cache, sc, t-1), folder(cache, sc, t+1),
                               box, extent[sc], dest)
                row = {"scroll": sc, "turn": t, "sites": response["sites"], "status": response["status"],
                       "row": box[0], "col": box[1], "height": box[2], "width": box[3]}
                for key in ("guide_support", "bracket_rim", "bracket_fill", "min_edge", "max_edge",
                            "reversals", "cross_any", "hold", "written"):
                    row[key] = response.get(key, "")
                rows.append(row)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--work", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    opt = parser.parse_args()
    write_csv(opt.output, actual_holes(opt.cache, opt.work))
