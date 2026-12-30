"""Freeze the masked input; independently reconstruct the holdout to score output."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import struct
import sys

import numpy as np
from scipy import ndimage

HERE = Path(__file__).resolve().parent
sys.path.insert(0, os.environ.get("WRAPFILL_REPAIR", str(HERE.parent / "repair")))
from benchmark import compare, scores, write_csv
from download import ROOT, SCANS, digest, mesh_jobs
from mesh import valid
from sampling import load_triplet, sample, shape
from summary import LARGE, group, validate

PINS = {
    "protocol.sha256": "52582b607e1c20e1d45ec13abac98c0732aa0d61d8a0eb6f82ac57eb46b98910",
    "results/holdout.csv": "783d2de5c5430dac1b8551329ec0f07589a57e39a47a60283c3959275cada853",
    "results/ct_test.csv": "86293d683f63fff8364661b562238938eb772d631834d0fa9effc4e3b02358be",
    "sha256.json": "500a3382654fe560ebf24fc961ed05b031f58b934da770cde864e6c56d71707d",
    "download.py": "5eadeaa4577b3d145035b737b81f5f0943dc58525ec714880ed66023acb36fb0",
    "summary.py": "c6c011a092fdcf72ee8f2dc76b058f2d0ab6b984e0077f85984133fb3b651748",
    "ct.py": "f677c09d91ea5e2b48a9e16d9a805cba93a6176b2453092091e41214691b998b",
    "sections.py": "2e882cfa3410661808393aacee9b81d8886aa0183a13fa50f813c1ab36188689",
}
KINDS = ("square", "strip", "oblique", "panel", "small")
N = {"square": 529, "strip": 341, "oblique": 497, "panel": 250, "small": 49}
KEYS = ("case", "scroll", "turn", "kind", "row", "col", "stride", "n")
AUDIT_KEYS = ("ceres_cap", "linear_solver", "sparse_backend", "free_parameters",
              "termination", "usable", "last_iteration", "initial_cost", "final_cost")
MASKED_SHA256 = "5876db5281446763324cceccf67dc60f752aada37b0f49fd9b1035b80a4e4c85"


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def release():
    for name, expected in PINS.items():
        if digest(ROOT / name) != expected:
            raise ValueError(f"Different repair release: {name}")
    for line in (ROOT / "protocol.sha256").read_text().splitlines():
        expected, name = line.split()
        if digest(ROOT / name) != expected:
            raise ValueError(f"Protocol file changed: {name}")
    rows = read_csv(ROOT / "results/holdout.csv")
    validate(rows)
    return group(rows, "case")


def check_objects(requests):
    expected = json.loads((ROOT / "sha256.json").read_text())
    for key, path, _ in requests:
        if digest(path) != expected[key]:
            raise ValueError(f"Different public input: {key}")


def identity(case):
    return dict(zip(KEYS, (case.name, case.scroll, case.turn, case.kind, case.row, case.col,
                           case.stride, int(case.missing.sum())), strict=True))


def cases(cache, table):
    check_objects(mesh_jobs(cache, "test"))
    seen = set()
    for scroll, info in SCANS.items():
        for turn in info["test"]:
            grid, step, guides = load_triplet(cache, scroll, turn)
            drawn = list(sample(grid, step, scroll, turn, 75))
            if Counter(c.kind for c in drawn) != {k: 15 for k in KINDS}:
                raise ValueError(f"Unexpected draw: {scroll} w{turn}")
            occupied = np.zeros(grid.shape[:2], bool)
            for index, case in enumerate(drawn):
                m = case.missing
                h, w = m.shape
                window = np.s_[case.row:case.row+h, case.col:case.col+w]
                expected = f"{scroll}_w{turn:03}_{index:03}_{KINDS[index % 5]}"
                if (case.name != expected or case.name in seen or case.name not in table
                        or case.stride != info["stride"] or not np.isclose(case.step, 20 * case.stride)
                        or m.sum() != N[case.kind] or not np.array_equal(m, shape(case.kind))
                        or not valid(case.xyz).all() or not np.array_equal(case.xyz, grid[window])
                        or occupied[window].any()):
                    raise ValueError(f"Draw mismatch: {expected}")
                occupied[window] = True
                seen.add(case.name)
                for row in table[case.name]:
                    if any(str(v) != row[k] for k, v in identity(case).items()):
                        raise ValueError(f"Release mismatch: {case.name} {row['method']}")
                if case.kind in LARGE:
                    if (m[:4].any() or m[-4:].any() or m[:, :4].any() or m[:, -4:].any()
                            or ndimage.label(m, np.ones((3, 3)))[1] != 1):
                        raise ValueError(f"Expected one surrounded component: {case.name}")
                    yield case, guides
            del guides, grid
    if seen != set(table) or len(seen) != 900:
        raise ValueError("Did not regenerate the full 900-case holdout")


def packet(case):
    a = case.source
    m = case.missing
    if (a.dtype != np.float32 or a.shape != (*m.shape, 3) or not (a[m] == -1).all()
            or not np.array_equal(valid(a), ~m) or not np.array_equal(a[~m], case.xyz[~m])):
        raise ValueError(f"Masking failure: {case.name}")
    return struct.pack("<II", *m.shape) + a.astype("<f4", copy=False).tobytes()


def spacing(source, mask):
    """Audit only: upper median of known horizontal/vertical lengths in the two-ring ROI."""
    rows, cols = np.nonzero(mask)
    roi = np.s_[rows.min()-2:rows.max()+3, cols.min()-2:cols.max()+3]
    x, k = source[roi].astype(float), ~mask[roi]
    edges = np.concatenate([np.diff(x, axis=0)[k[1:] & k[:-1]],
                            np.diff(x, axis=1)[k[:, 1:] & k[:, :-1]]])
    return np.sort(np.linalg.norm(edges, axis=1))[len(edges) // 2]


def measure(case, frame, result):
    if len(result) != len(frame) - 4:
        raise ValueError(f"Truncated output: {case.name}")
    filled, = struct.unpack_from("<i", result)
    m, source = case.missing, case.source
    pred = np.frombuffer(result, dtype="<f4", offset=4).reshape(source.shape)
    moved = int(np.any(pred[~m].view("<u4") != source[~m].view("<u4"), axis=1).sum())
    invalid = int((~valid(pred[m])).sum())
    errors = []
    if filled != m.sum():
        errors.append("exception" if filled == -1 else "fill_count")
    if invalid:
        errors.append("invalid_fill")
    if moved:
        errors.append("changed_anchor")
    row = {**identity(case), "method": "villa", "height": m.shape[0], "width": m.shape[1],
           "step_vox": case.step, "voxel_um": SCANS[case.scroll]["pitch_um"],
           "roi_unit_vox": spacing(source, m), "filled": filled, "invalid_fill": invalid,
           "changed_anchors": moved, "status": ";".join(errors) or "ok",
           "input_sha256": sha256(frame).hexdigest(), "output_sha256": sha256(result).hexdigest()}
    if not errors:
        row.update(scores(case, "villa", pred))
    return row, pred


def join_audit(rows, path, output_hash):
    """Only the optional, byte-identical diagnostic replay has solver summaries."""
    with path.open(newline="") as f:
        records = csv.reader(f)
        if next(records, []) != ["MATCH", MASKED_SHA256, output_hash]:
            raise ValueError("Diagnostic replay does not match the scored streams")
        for row, record in zip(rows, records, strict=True):
            values = dict(zip(AUDIT_KEYS, record[1:], strict=True))
            if (record[0] != "CERES" or int(values["ceres_cap"]) != 2000
                    or int(values["free_parameters"]) != 3 * row["n"]
                    or values["linear_solver"] != "SPARSE_NORMAL_CHOLESKY"):
                raise ValueError(f"Unexpected diagnostic solve: {row['case']}")
            row.update(values)


def controls(case, guides, records, matches):
    """Refit from masked coordinates. Keep the paired release numbers for reporting."""
    pred, run = compare(case.source, case.missing, case.step, guides)
    out = {}
    for method in ("vc", "guided"):
        out[method] = pred[method]
        ref, = [r for r in records if r["method"] == method]
        score = scores(case, method, pred[method])
        for field in ("mean_normal_um", "mean_xyz_um", "p95_normal_um"):
            if not np.isclose(float(ref[field]), score[field], atol=.01, rtol=0):
                raise ValueError(f"Control mismatch: {case.name} {method} {field}")
        values = {**score, **{k: run[k] for k in (method+"_ok", method+"_nit")}}
        exact = all(ref[k] == (f"{v:.8f}" if isinstance(v, (float, np.floating)) else str(v))
                    for k, v in values.items())
        matches[method, exact] += 1
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "score"))
    parser.add_argument("--cache", type=Path, default=ROOT / "cache")
    parser.add_argument("--masked", type=Path, required=True)
    parser.add_argument("--predictions", type=Path)
    parser.add_argument("--audit", type=Path, help="Optional byte-checked replay log from run.sh")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--ct", action="store_true", help="Render the 12 scheduled squares after scoring")
    parser.add_argument("--recheck", action="store_true", help="Also refit and check both controls on all 540 cases")
    args = parser.parse_args()
    table = release()
    pool = cases(args.cache, table)
    if args.action == "prepare":
        frames = [packet(c) for c, _ in pool]
        if len(frames) != 540 or sha256(b"".join(frames)).hexdigest() != MASKED_SHA256:
            raise ValueError("Different primary sample or masked input bytes")
        with args.masked.open("xb") as stream:
            stream.writelines(frames)
        print("900 windows matched; 540 blinded frames:", digest(args.masked))
        return
    if not args.predictions or not args.out:
        parser.error("score requires --predictions and --out")
    if digest(args.masked) != MASKED_SHA256:
        raise ValueError("Different masked stream")
    masked = BytesIO(args.masked.read_bytes())
    results = BytesIO(args.predictions.read_bytes())
    rows, squares = [], []
    matches = Counter()
    for case, guides in pool:
        frame = packet(case)
        if masked.read(len(frame)) != frame:
            raise ValueError(f"Wrong input bytes: {case.name}")
        row, pred = measure(case, frame, results.read(len(frame)-4))
        for ref in table[case.name]:
            if ref["method"] in ("guided", "vc"):
                row[ref["method"] + "_mean_normal_um"] = ref["mean_normal_um"]
        rows.append(row)
        illustrate = args.ct and case.index == 0 and row["status"] == "ok"
        if illustrate or args.recheck:
            fitted = controls(case, guides, table[case.name], matches)
            if illustrate:
                squares.append((case, {"villa": pred, **fitted}))
    if len(rows) != 540 or masked.read(1) or results.read(1):
        raise ValueError("Wrong frame count or trailing bytes")
    args.out.mkdir(parents=True, exist_ok=False)
    print("Cases:", Counter(r["status"] for r in rows), "output:", digest(args.predictions))
    if matches:
        print("Exact control scores and optimizer flags:", dict(matches), flush=True)
    if any(r["status"] != "ok" for r in rows):
        write_csv(args.out / "cases.csv", rows)
        raise SystemExit("See cases.csv for failures; full comparison withheld.")
    if args.audit:
        join_audit(rows, args.audit, digest(args.predictions))
    write_csv(args.out / "cases.csv", rows)
    if args.ct:
        from views import render_all
        render_all(args.cache, args.out, squares, check_objects)


if __name__ == "__main__":
    main()
