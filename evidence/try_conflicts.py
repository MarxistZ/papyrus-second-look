"""Test the geometry CLI path on measured conflicts, without CT or manual masks."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
import tifffile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/"repair"), str(ROOT/"scanfit")]
from benchmark import write_csv
from conflict_selection import conflicts
from crossings import count_crossings
from ct import SHAPE
from download import NAMES, SCANS, digest, folder
from mesh import read
from repair import fingerprint, run
from sampling import load_triplet
from solver import estimate
from verify_output import indices


def inputs(args):
    for name, cache, directory in (("original", args.old_cache, ROOT/"repair"),
                                   ("first", args.cache, ROOT/"scanfit"),
                                   ("directions", args.directions_cache, ROOT/"scanfit/directions")):
        old = name == "original"
        manifest = json.loads((directory/("sha256.json" if old else "mesh-sha256.json")).read_text())
        spec = SCANS if old else json.loads((directory/"triplets.json").read_text())
        for sc in ("PHerc0139", "PHerc0172"):
            for t in spec[sc]["test" if old else "targets"]:
                paths = [folder(cache, sc, n) for n in (t, t-1, t+1)]
                for path, turn in zip(paths, (t, t-1, t+1)):
                    prefix = spec[sc]["meshes"][str(turn)]
                    for file in NAMES:
                        if digest(path/file) != manifest[prefix+file]:
                            raise ValueError("Mesh digest mismatch")
                yield name, cache, sc, t, paths


def verify(path, record, chart, box, mask, fit):
    if record["status"] == "HOLD":
        if path.exists() or record["written"]:
            raise ValueError("Held output on disk")
        return
    r, c, h, w = box
    expected = chart.copy()
    expected[r:r+h, c:c+w][mask] = fit[mask]
    saved = np.stack([tifffile.imread(path/f"{axis}.tif") for axis in "xyz"], axis=-1)
    np.testing.assert_array_equal(expected.view("u4"), saved.view("u4"))
    if not record["written"] or fingerprint(saved) != record["output_xyz_sha256"]:
        raise ValueError("Export mismatch")


def check(cache, sc, turn, paths, label):
    chart, step, guides = load_triplet(cache, sc, turn)
    faces = indices(cache, sc, turn, step)
    ranked = [(n, b) for n, b in conflicts(chart, step, guides)
              if max(b[2:]) <= 48 and (b[2]-8)*(b[3]-8) <= 1800]
    for rank in (1, 2):
        row = dict(cohort=label, scroll=sc, turn=turn, rank=rank, detected=len(ranked))
        with TemporaryDirectory() as tmp:
            dest = Path(tmp)/"fit"
            try:
                result = run(*paths, None, SHAPE[sc], dest, conflict=rank)
            except (ValueError, ArithmeticError, RuntimeError) as exc:
                if dest.exists():
                    raise ValueError("Unexpected files after input error") from exc
                state = "NO REGION" if rank > len(ranked) else "ERROR"
                yield dict(row, status=state, hold=str(exc))
                continue
            count, box = ranked[rank-1]
            if (list(box) != result["box_rc_hw"] or count != result["conflict"]["flagged_sites"]
                    or result["target_xyz_sha256"] != fingerprint(chart)):
                raise ValueError("Different selection or input")
            r, c, h, w = box
            original = chart[r:r+h, c:c+w].copy()
            missing = np.zeros((h, w), bool)
            missing[4:-4, 4:-4] = True
            source = original.copy()
            source[missing] = -1.
            pred, _ = estimate(source, missing, step, guides, controls=True)
            row.update(status=result["status"], hold=result["hold"], flagged=count,
                       row=r, col=c, height=h, width=w, sites=result["sites"], quads=result["quads"],
                       target_cross=result["target_intersections"]["cross_any"])
            methods = dict(original=original, midpoint=pred["mid_elastic"],
                           half=(pred["elastic"]+pred["mid_elastic"])*.5, rim=pred["guided"])
            for key, surface in methods.items():
                checked = count_crossings(surface, missing, faces)
                if checked["quads"] != row["quads"]:
                    raise ValueError("Mismatched affected cells")
                row[key+"_cross"] = checked["cross_any"]
                d = np.linalg.norm(surface[missing].astype(float)-original[missing], axis=1)
                row[key+"_mean_movement_um"] = float(d.mean()*SCANS[sc]["pitch_um"])
            if (row["rim_cross"] != result["cross_any"]
                    or row["original_cross"] != result["previous_guide_intersections"]["cross_any"]
                    or (not row["hold"] and (row["target_cross"] or row["rim_cross"]))):
                raise ValueError("Full-chart crossing mismatch")
            verify(dest, result, chart, box, missing, pred["guided"])
            yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("old-cache", "cache", "directions-cache", "out"):
        p.add_argument("--"+k, type=Path, required=True)
    opt = p.parse_args()
    if opt.out.exists() or opt.out.is_symlink():
        p.error("Choose a new CSV file")
    expected = "bbb72f8b20825c324e6c290ea9464972c977f555b90cafdfbb6b795df71775bf"
    if sha256((ROOT/"evidence/CONFLICT_PLAN.md").read_bytes()).hexdigest() != expected:
        raise ValueError("Selection plan changed")
    rows = []
    for label, cache, scroll, turn, charts in inputs(opt):
        rows.extend(check(cache, scroll, turn, charts, label))
        print(scroll, turn, rows[-2]["status"], rows[-1]["status"], flush=True)
    if len(rows) != 46 or len({(r["scroll"], r["turn"]) for r in rows}) != 23:
        raise ValueError("Incomplete set of attempted regions")
    write_csv(opt.out, rows)
    print(Counter(r["status"] for r in rows))
