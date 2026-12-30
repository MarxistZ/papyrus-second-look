"""Re-run every original large-gap offer through the current geometry exporter."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import zlib

import numpy as np
import tifffile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/"repair"), str(ROOT/"triage")]
from benchmark import scores, write_csv
from crossings import GuideFaces, count_crossings
from ct import SHAPE
from download import SCANS, digest, folder, mesh_jobs
from mesh import read, write
from repair import fingerprint, run
from sampling import load_triplet, sample
from solver import estimate
from study import aggregate, POLICIES


def records(name):
    with (ROOT/"repair/results"/name).open(newline="") as f:
        return {r["case"]: r for r in csv.DictReader(f) if r["method"] == "guided"
                and r["kind"] in ("strip", "oblique", "square")}


def check_map(package, report):
    """Verify the reviewer's readback and count the actual decompressed flags."""
    from inspect_gap import map_digest
    from review_stack import candidate

    stored, _ = candidate(package)
    if stored != json.loads(json.dumps(report)) or stored["priority"]["status"] != "REVIEW":
        raise ValueError("Report or ranking eligibility changed")
    path = package/"changes.zarr"
    if map_digest(path) != stored["coverage"]["map_sha256"]:
        raise ValueError("Map digest mismatch")
    counts = np.zeros(16, dtype=np.int64)
    chunks = 0
    for file in (path/"0").glob("[0-9]*"):
        flags = np.frombuffer(zlib.decompress(file.read_bytes()), np.uint8)
        if len(flags) != 32**3 or flags.max() > 15 or not flags.any():
            raise ValueError("Unexpected change-map block")
        counts += np.bincount(flags, minlength=16)
        chunks += 1
    actual = {str(i): int(n) for i, n in enumerate(counts) if i and n}
    if not chunks or actual != stored["coverage"]["nonzero_counts"]:
        raise ValueError("Wrong change-map counts")
    return chunks


def held_controls(cache, c, masked, report):
    """Repeat a new veto without the exporter's spatial crop, including controls."""
    _, step, guides = load_triplet(cache, c.scroll, c.turn)
    fit, _ = estimate(c.source, c.missing, step, guides, controls=True)
    fit["original"] = c.xyz
    fit["half"] = .5*fit["elastic"] + .5*fit["mid_elastic"]
    faces = [GuideFaces(masked, step)]
    hits = {key: count_crossings(fit[key], c.missing, faces)
            for key in ("original", "mid_elastic", "half", "guided")}
    if hits["guided"] != report["target_intersections"]:
        raise ValueError("Full index disagrees with the bounded index")
    print(c.name, "target crossings out of", hits["guided"]["quads"],
          {k: v["cross_any"] for k, v in hits.items()}, flush=True)


def queue(rows):
    """Restrict the recorded out-of-fold scores, without fitting a new model."""
    with (ROOT/"triage/out_of_fold.csv").open(newline="") as f:
        prior = {r["case"]: r for r in csv.DictReader(f) if r["offer"] == "True"}
    if prior.keys() != {r["case"] for r in rows}:
        raise ValueError("Queue and original exporter disagree")
    retained = []
    for row in rows:
        r = prior[row["case"]]
        if int(r["target"]) != (int(row["prior_over100"]) > 0) or row["scroll"] != r["scroll"]:
            raise ValueError("Unexpected original label")
        if row["decision"] == "REVIEW":
            retained.append({**r, "target": int(r["target"]), **{k: float(r[k]) for k in POLICIES}})
    print("Restricted queue:", aggregate(retained)["total"])


def evaluate(cache, maps=False):
    if maps:
        from inspect_gap import process
    chunks = 0
    offers, scores0 = records("crossings.csv"), records("holdout.csv")
    pins = json.loads((ROOT/"repair/sha256.json").read_text())
    for key, path, _ in mesh_jobs(cache, "test"):
        if digest(path) != pins[key]:
            raise ValueError("Changed source chart: "+key)
    if (offers.keys() != scores0.keys() or len(offers) != 540
            or sum(r["offer"] == "True" for r in offers.values()) != 233):
        raise ValueError("Unexpected original screening table")
    for sc, spec in SCANS.items():
        stride = spec["stride"]
        shape = (37076, 15229, 15229) if sc == "PHerc1667" else SHAPE[sc]
        for t in spec["test"]:
            with TemporaryDirectory() as temp:
                root = Path(temp)
                target, meta = read(folder(cache, sc, t))
                target = target[::stride, ::stride].copy()
                step = stride/meta["scale"][0]
                guides = []
                for n in (t-1, t+1):
                    source = folder(cache, sc, n)
                    if stride == 1:
                        guides.append(source)
                    else:
                        path = root/source.name
                        write(path, read(source)[0][::stride, ::stride], [1/step]*2)
                        guides.append(path)
                for c in sample(target, step, sc, t, 75):
                    if c.name not in offers or offers[c.name]["offer"] != "True":
                        continue
                    h, w = c.missing.shape
                    region = np.s_[c.row:c.row+h, c.col:c.col+w]
                    masked = target.copy()
                    masked[region] = c.source
                    with TemporaryDirectory(dir=root) as tmp:
                        src, out = Path(tmp)/"source", Path(tmp)/"candidate"
                        write(src, masked, [1/step]*2)
                        box = (c.row, c.col, h, w)
                        if maps:
                            package = Path(tmp)/"review"
                            report = process(src, *guides, box, shape, spec["pitch_um"], package)
                            out = package/"review.tifxyz"
                            if report["written"]:
                                chunks += check_map(package, report)
                            elif list(package.iterdir()) != [package/"review.json"]:
                                raise ValueError("Unexpected artifact for held proposal")
                        else:
                            report = run(src, *guides, box, shape, output=out)
                        if (report["input_xyz_sha256"][0] != fingerprint(masked)
                                or not report["guided_ok"] or report["cross_any"] != 0):
                            raise ValueError("Original decision changed before the target check: "+c.name)
                        cross = report["target_intersections"]["cross_any"]
                        if (report["written"] != (cross == 0) or out.exists() != report["written"]
                                or (report["written"] and report.get("patch_cross_any") != 0)
                                or (report["status"] == "REVIEW") != report["written"]):
                            raise ValueError("Unexpected export: "+c.name)
                        prior = scores0[c.name]
                        if report["written"]:
                            saved = np.stack([tifffile.imread(out/f"{k}.tif") for k in "xyz"], -1)
                            delta = (saved.view("u4") != masked.view("u4")).any(-1)
                            np.testing.assert_array_equal(delta[region], c.missing)
                            if delta.sum() != c.missing.sum() or fingerprint(saved) != report["output_xyz_sha256"]:
                                raise ValueError("Readback changed unselected sites")
                            observed = scores(c, "guided", saved[region])
                            for key in ("mean_normal_um", "mean_xyz_um", "over100", "flips_ref"):
                                if abs(observed[key] - float(prior[key])) > 1e-6:
                                    raise ValueError("Saved score changed: "+c.name)
                        else:
                            held_controls(cache, c, masked, report)
                        yield dict(case=c.name, scroll=sc, turn=t, stride=stride, kind=c.kind,
                                   prior_mean_normal_um=prior["mean_normal_um"], prior_over100=prior["over100"],
                                   target_cross=cross, sites=report["sites"], decision=report["status"],
                                   hold=report["hold"], output_xyz_sha256=report.get("output_xyz_sha256", ""))
            print(sc, t, "checked", flush=True)
    if maps:
        print("Verified nonempty change-map blocks:", chunks)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--maps", action="store_true", help="Also write and check the sparse maps (requires coverage build)")
    opt = p.parse_args()
    if opt.out.exists() or opt.out.is_symlink():
        p.error("Choose a new output file")
    rows = list(evaluate(opt.cache, opt.maps))
    if len(rows) != 233 or len({r["case"] for r in rows}) != 233:
        raise ValueError("Missing or duplicate case")
    queue(rows)
    write_csv(opt.out, rows)
    print(Counter(r["decision"] for r in rows))
    print("Offered cases with a discrepancy >100 microns:",
          sum(int(r["prior_over100"]) > 0 for r in rows if r["decision"] == "REVIEW"))
