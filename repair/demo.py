"""Create and fill a blind opening on the first development window."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import tifffile

from benchmark import scores
from ct import SHAPE
from download import folder
from mesh import read, write
from repair import run
from sampling import sample


def demo(cache, work):
    scroll = "PHerc0139"
    original, meta = read(folder(cache, scroll, 36))
    case = next(sample(original, 1 / meta["scale"][0], scroll, 36))
    h, w = case.missing.shape
    region = np.s_[case.row:case.row+h, case.col:case.col+w]
    incomplete = original.copy()
    incomplete[region] = case.source
    damaged = work / "masked.tifxyz"
    output = work / "review.tifxyz"
    write(damaged, incomplete, meta["scale"])
    details = run(damaged, folder(cache, scroll, 35), folder(cache, scroll, 37),
                  (case.row, case.col, h, w), SHAPE[scroll], output)
    if not details["written"]:
        raise RuntimeError(details)
    result = np.stack([tifffile.imread(output / f"{d}.tif", maxworkers=1) for d in "xyz"], axis=-1)
    changed = np.any(result.view(np.uint32) != incomplete.view(np.uint32), axis=-1)
    if changed.sum() != case.missing.sum() or not np.array_equal(changed[region], case.missing):
        raise ValueError("Changed coordinates outside the requested mask")
    scored = scores(case, "guided", result[region])
    record = {"case": case.name, "mean_normal_um": float(scored["mean_normal_um"]),
              "mean_xyz_um": float(scored["mean_xyz_um"]), "anchors_verified": int((~changed).sum()),
              **details}
    (work / "readback.json").write_text(json.dumps(record, indent=2) + "\n")
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--work", type=Path, default=Path("demo"))
    args = parser.parse_args()
    print(json.dumps(demo(args.cache, args.work), indent=2))
