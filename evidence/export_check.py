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
from study import aggregate, POLICIES, read as read_study


def records(name):
    return read_study(ROOT/"repair/results"/name)


def check_scores(c, observed, expected):
    """Retain the original strict comparison to the archived benchmark."""
    for key in ("mean_normal_um", "mean_xyz_um", "over100", "flips_ref"):
        delta = abs(observed[key] - float(expected[key]))
        if not np.isfinite(delta) or delta > 1e-6:
            raise ValueError(f"Saved score changed: {c.name} {key} "
                             f"({observed[key]} vs {expected[key]}). "
                             "For a separate same-machine readback test use --local-fit.")


def local_readback(c, guides, saved, report):
    """Repeat the masked benchmark fit independently of the export and file paths."""
    pred, info = estimate(c.source, c.missing, c.step, guides)
    expected = pred["guided"]
    if info["guided_nit"] != report["guided_nit"] or info["guided_ok"] != report["guided_ok"]:
        raise ValueError("Exporter and local solver disagree: "+c.name)
    if saved is not None:
        if saved.dtype != np.float32 or saved.shape != expected.shape:
            raise ValueError("Wrong local readback shape or precision: "+c.name)
        np.testing.assert_array_equal(saved.view("u4"), expected.view("u4"), err_msg=c.name)
    # Expose the concealed reference only for scoring, including the held trial.
    measured = scores(c, "guided", expected)
    return {"local_"+k: measured[k] for k in ("mean_normal_um", "mean_xyz_um", "over100", "flips_ref")}


def compare_release(rows):
    """Same-machine readback and cross-machine agreement are separate questions."""
    with (ROOT/"evidence/exports.csv").open(newline="") as f:
        released = {r["case"]: r for r in csv.DictReader(f)}
    if len(rows) != len(released) or {r["case"] for r in rows} != released.keys():
        raise ValueError("Different original candidate set")
    changed = [r["case"] for r in rows if r["decision"] != released[r["case"]]["decision"]]
    hashes = sum(r["output_xyz_sha256"] != released[r["case"]]["output_xyz_sha256"]
                 for r in rows if r["decision"] == released[r["case"]]["decision"] == "REVIEW")
    largest = max(abs(r["local_mean_normal_um"] - float(r["prior_mean_normal_um"])) for r in rows)
    print("Same-machine readback complete. Different output hashes among common copies:", hashes)
    print("Largest absolute change in case mean normal error (µm):", largest)
    print("Decisions differing from the release:", changed)
    return changed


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


def evaluate(cache, maps=False, local_fit=False):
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
                reference = load_triplet(cache, sc, t)[2] if local_fit else None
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
                                or not report["guided_ok"] or report.get("cross_any") != 0):
                            raise ValueError("Original decision changed before the target check: "+c.name)
                        cross = report["target_intersections"]["cross_any"]
                        if (report["written"] != (cross == 0) or out.exists() != report["written"]
                                or (report["written"] and report.get("patch_cross_any") != 0)
                                or (report["status"] == "REVIEW") != report["written"]):
                            raise ValueError("Unexpected export: "+c.name)
                        prior = scores0[c.name]
                        saved_region = None
                        if report["written"]:
                            saved = np.stack([tifffile.imread(out/f"{k}.tif") for k in "xyz"], -1)
                            delta = (saved.view("u4") != masked.view("u4")).any(-1)
                            np.testing.assert_array_equal(delta[region], c.missing)
                            if delta.sum() != c.missing.sum() or fingerprint(saved) != report["output_xyz_sha256"]:
                                raise ValueError("Readback changed unselected sites")
                            saved_region = saved[region]
                            if not local_fit:
                                check_scores(c, scores(c, "guided", saved_region), prior)
                        else:
                            held_controls(cache, c, masked, report)
                        extra = local_readback(c, reference, saved_region, report) if local_fit else {}
                        yield dict(case=c.name, scroll=sc, turn=t, stride=stride, kind=c.kind,
                                   prior_mean_normal_um=prior["mean_normal_um"], prior_over100=prior["over100"],
                                   target_cross=cross, sites=report["sites"], decision=report["status"],
                                   hold=report["hold"], output_xyz_sha256=report.get("output_xyz_sha256", ""),
                                   **extra)
            print(sc, t, "checked", flush=True)
    if maps:
        print("Verified nonempty change-map blocks:", chunks)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--maps", action="store_true", help="Also write and check the sparse maps (requires coverage build)")
    p.add_argument("--local-fit", action="store_true",
                   help="Check each written coordinate against a second fit on this machine; report drift from the release")
    opt = p.parse_args()
    if opt.out.exists() or opt.out.is_symlink():
        p.error("Choose a new output file")
    rows = list(evaluate(opt.cache, opt.maps, opt.local_fit))
    if len(rows) != 233 or len({r["case"] for r in rows}) != 233:
        raise ValueError("Missing or duplicate case")
    if not opt.local_fit:
        queue(rows)
    write_csv(opt.out, rows)
    print(Counter(r["decision"] for r in rows))
    field = "local_over100" if opt.local_fit else "prior_over100"
    print("Offered cases with a discrepancy >100 microns:",
          sum(int(r[field]) > 0 for r in rows if r["decision"] == "REVIEW"))
    if opt.local_fit and compare_release(rows):
        raise SystemExit("Decisions changed; inspect the saved comparison before interpreting it.")
