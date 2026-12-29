"""Export four aligned TIFXYZ crops for the first square on each held-out scroll."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile

from benchmark import scores
from download import SCANS, folder
from mesh import read, write
from repair import run
from sampling import load_triplet, sample
from solver import estimate


def make(cache, work, scroll):
    info = SCANS[scroll]
    turn = info["test"][0]
    x, step, guides = load_triplet(cache, scroll, turn)
    c = next(sample(x, step, scroll, turn))
    target = work / c.name
    scale = [1/step] * 2
    extent = {"PHerc0139": (20974, 6621, 6621), "PHerc0172": (20820, 6700, 9100),
              "PHerc1667": (37076, 15229, 15229)}[scroll]
    write(target / "masked.tifxyz", c.source, scale)
    with TemporaryDirectory(dir=work) as tmp:
        pair = []
        for t in (turn-1, turn+1):
            src = folder(cache, scroll, t)
            if c.stride > 1:
                g, _ = read(src)
                src = Path(tmp) / src.name
                write(src, g[::c.stride, ::c.stride], scale)
            pair.append(src)
        output = target / "review.tifxyz"
        log = run(target / "masked.tifxyz", *pair, (0, 0, *c.missing.shape), extent, output)
    if not log["written"]:
        raise ValueError("Hold on example: " + c.name + " " + log["hold"])
    saved = np.stack([tifffile.imread(output / f"{k}.tif", maxworkers=1) for k in "xyz"], axis=-1)
    pred, _ = estimate(c.source, c.missing, c.step, guides, controls=True)
    np.testing.assert_array_equal(saved, pred["guided"])
    mixed = .5 * pred["elastic"] + .5 * pred["mid_elastic"]
    write(target / "comparison-only.tifxyz", mixed, scale, {"status": "50:50 control only; unchecked"})
    write(target / "reference.tifxyz", c.xyz, scale)
    report = {"sample": scroll, "volume": info["volume"], "turn": turn, "stride": c.stride,
              "region_rc_hw": [c.row, c.col, *c.missing.shape], "decision": log,
              "mean_normal_um": {k: float(scores(c, k, v)["mean_normal_um"])
                                 for k, v in (("guided", saved), ("half", mixed))}}
    (target / "readback.json").write_text(json.dumps(report, indent=2) + "\n")
    print(c.name, report["mean_normal_um"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=False)
    for scroll in SCANS:
        make(args.cache, args.work, scroll)
    (args.work / "DATA.md").write_bytes(Path(__file__).with_name("DATA.md").read_bytes())
    (args.work / "README.md").write_text(
        "# Three development-independent review crops\n\n"
        "These are the first scheduled squares on PHerc0139 w026, PHerc0172 w056 and PHerc1667 w029. "
        "All coordinates are in the matching full-resolution volume frame. The latter chart uses every third node. "
        "Use the volume identifier in each readback.json. The selection is fixed, including a case where the control wins.\n\n"
        "- masked.tifxyz: input with 529 missing coordinates.\n"
        "- comparison-only.tifxyz: the unchecked 50:50 blend of the two elastic controls.\n"
        "- review.tifxyz: output of the guarded repair. Inspect on the scan before relying on it.\n"
        "- reference.tifxyz: released positions previously hidden from the fit.\n\n"
        "Derived data: Vesuvius Challenge, CC BY-NC 4.0. See DATA.md. The crops are not newly unwrapped areas.\n"
    )
