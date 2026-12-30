"""Exercise the integrated exporter on the frozen, naturally missing placements."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile

from inspect_gap import process
from review_stack import candidate
from download import SCANS
from mesh import read
from natural import NATIVE_SHAPE
from real_extra import DATA, charts, cohort, rows, scan


def selected(window):
    """Convert an oriented anchor origin back to an axis-aligned chart box."""
    d, h, w = window.direction, window.height, window.width
    r = window.row - (h-1 if d == "up" else 0)
    c = window.col - (h-1 if d == "left" else 0)
    if d in ("left", "right"):
        h, w = w, h
    return (r, c, h, w), d if window.panel else None


def check(original, followup, extra):
    plan = json.loads((DATA/"requests.json").read_text())
    pins = json.loads((DATA/"scan-sha256.json").read_text())
    windows = cohort(plan)
    inputs = charts(windows, original, followup)
    scan(inputs, original, extra, plan, pins, False)
    results = {r["case"]: r for r in rows(DATA/"trials.csv")}
    decisions = Counter()
    for w in windows:
        row = results[w.name]
        level = int(row["level"])
        sc, t = w.scroll, w.turn
        target, a, b = [inputs.mesh[sc][k] for k in (t, t-1, t+1)]
        pitch = SCANS[sc]["pitch_um"]
        box, direction = selected(w)
        with TemporaryDirectory() as tmp:
            dest = Path(tmp)/"inspection"
            report = process(target, a, b, box, NATIVE_SHAPE[sc], pitch, dest, edge=direction,
                             ct=extra/"ct"/sc/str(level), ct_factor=2**level)
            ct = report["ct"]
            allowed = row["ct_review"] == "True"
            if (report["written"] != allowed or report["status"] != ("REVIEW" if allowed else "HOLD")
                    or ct["status"] != row["ct_status"] or ct["ct_chunks"] != int(row["chunks"])
                    or report["before_ct"]["cross_any"] != int(row["original_cross_any"])
                    or report["cross_any"] != int(row["local_cross_any"])
                    or report["target_intersections"]["cross_any"] != int(row["local_target_cross_any"])
                    or abs(ct["actual_mean_voxels"]*2**level*pitch - float(row["actual_mean_um"])) > .0001):
                raise ValueError("Export disagrees with the research run: " + w.name)
            if allowed:
                candidate(dest)
                saved = np.stack([tifffile.imread(dest/"review.tifxyz"/f"{k}.tif") for k in "xyz"], -1)
                chart = read(target)[0]
                if w.panel:
                    chart, missing = w.checked(chart)
                else:
                    missing = np.zeros(chart.shape[:2], dtype=bool)
                    missing[w.row:w.row+w.height, w.col:w.col+w.width] = w.checked(chart)[1]
                changed = (chart.view("u4") != saved.view("u4")).any(-1)
                np.testing.assert_array_equal(changed, missing)
            elif list(dest.iterdir()) != [dest/"review.json"]:
                raise ValueError("Unexpected output on a held region")
            decisions[report["status"]] += 1
            print(w.name, report["status"], report["hold"], flush=True)
    if decisions != {"HOLD": 7, "REVIEW": 27}:
        raise ValueError(decisions)
    print("All 34 decisions and output masks matched.", decisions)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("original", "followup", "extra"):
        p.add_argument("--"+k, type=Path, required=True)
    args = p.parse_args()
    check(args.original.resolve(), args.followup.resolve(), args.extra.resolve())
