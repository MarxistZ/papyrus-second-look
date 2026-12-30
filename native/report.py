"""Validate the paired tables and rebuild the comparison without loading meshes or CT."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re

import numpy as np

from compare import AUDIT_KEYS, HERE, KEYS, LARGE, MASKED_SHA256, ROOT, SCANS, digest, group, read_csv, release, shape
from summary import average, interval, matched, measure

METHODS = ("villa", "vc", "guided")


def checked(rows, holdout):
    expected = {name: records for name, records in holdout.items() if records[0]["kind"] in LARGE}
    if len(rows) != 540 or set(r["case"] for r in rows) != set(expected):
        raise ValueError("Expected exactly the 540 primary cases")
    for row in rows:
        case = row["case"]
        if row["method"] != "villa" or any(row[k] != r[k] for r in expected[case] for k in KEYS):
            raise ValueError(f"Unmatched case: {case}")
        for r in expected[case]:
            if r["method"] in ("guided", "vc") and row[r["method"] + "_mean_normal_um"] != r["mean_normal_um"]:
                raise ValueError(f"Different comparator score: {case}")
        if (row["status"] != "ok" or row["n"] != row["filled"] or int(row["changed_anchors"])
                or int(row["invalid_fill"]) or (int(row["height"]), int(row["width"])) != shape(row["kind"]).shape
                or float(row["voxel_um"]) != SCANS[row["scroll"]]["pitch_um"]
                or not np.isclose(float(row["step_vox"]), 20 * int(row["stride"]))
                or not all(re.fullmatch("[a-f0-9]{64}", row[k]) for k in ("input_sha256", "output_sha256"))
                or not all(np.isfinite(float(row[k])) and float(row[k]) >= 0 for k in
                           ("mean_normal_um", "mean_xyz_um", "p95_normal_um", "max_normal_um", "roi_unit_vox"))
                or not 0 <= int(row["over150"]) <= int(row["over100"]) <= int(row["over50"]) <= int(row["n"])):
            raise ValueError(f"Invalid output record: {case}")
        if "termination" in row and (row["ceres_cap"] != "2000" or row["linear_solver"] != "SPARSE_NORMAL_CHOLESKY"
                or int(row["free_parameters"]) != 3 * int(row["n"]) or not row["termination"]
                or row["usable"] not in ("0", "1") or not -1 <= int(row["last_iteration"]) <= 2000):
            raise ValueError(f"Unexpected solver record: {case}")
    controls = group([r for entries in expected.values() for r in entries if r["method"] in METHODS], "method")
    return {"villa": rows, "vc": controls["vc"], "guided": controls["guided"]}


def geometry(pool):
    native = pool["villa"]
    sites = sum(int(r["n"]) for r in native)
    anchors = sum(int(r["height"]) * int(r["width"]) for r in native) - sites
    if (sites, anchors) != (246060, 256320):
        raise ValueError("Unexpected vertex or collar count")
    lines = ["# Direct InpaintSurface comparison", "",
             f"**{len(native)}/540** planned holes scored, **{sites:,}/246,060** vertices filled. "
             f"All {anchors:,} measured float32 anchors were bit-preserved. No invalid fills or API exceptions. "
             "All estimates count, including review holds and iteration limits.", "",
             "`villa` calls the pinned C++ kernel with its defaults. `vc` is the earlier Python loss approximation. "
             "`guided` uses two adjacent windings. Both comparators use the paired release scores. "
             "See [the approach and limitations](../README.md), [each C++ result](cases.csv) "
             "and [the original comparison](../../repair/results/holdout.csv).", "",
             "## Geometry", "",
             "N is absolute error along the concealed mesh normal. XYZ is Euclidean error. "
             "Both are in µm and give each hole equal weight. P95 averages within-hole 95th percentiles. "
             "The >100 column counts individual vertices by N. Flips counts windows with at least one "
             "nonpositive orientation test relative to the released trace, using both quad diagonals.", "",
             "| Sample | Method | Holes | Mean N | Mean XYZ | P95 N | >100 µm | Rate | Flips |",
             "|:--|:--|--:|--:|--:|--:|--:|--:|--:|"]
    for label in ("All", *SCANS):
        for method, values in pool.items():
            sub = [r for r in values if label == "All" or r["scroll"] == label]
            q = measure(sub)
            lines.append(f"| {label} | `{method}` | {len(sub)} | {q['normal']:.2f} | {q['xyz']:.2f} | "
                         f"{q['p95']:.2f} | {q['bad']:,} | {100*q['bad']/q['n']:.2f}% | {q['flips']} |")
    lines += ["", "### Paired normal errors", "",
              "Δ = first minus second, in µm; positive favors the second method. "
              "Wins, ties and losses are for the second method using eight-decimal per-case scores. "
              "Intervals are descriptive: 20,000 paired resamples of four target turns within each fixed scroll. "
              "Windows from one scroll can be correlated.", "",
              "| First | Second | Δ µm | 95% interval | Δ / first | Wins / ties / losses |",
              "|:--|:--|--:|--:|--:|--:|"]
    for a, b in (("villa", "guided"), ("villa", "vc"), ("vc", "guided")):
        diff = matched(pool[a], pool[b])
        lo, hi = interval(pool[a], pool[b])
        lines.append(f"| `{a}` | `{b}` | {diff.mean():.2f} | [{lo:.2f}, {hi:.2f}] | "
                     f"{100 * diff.mean() / average(pool[a]):.2f}% | "
                     f"{(diff > 0).sum()} / {(diff == 0).sum()} / {(diff < 0).sum()} |")
    gap = abs(matched(native, pool["vc"]))
    largest = pool["vc"][np.argmax(gap)]
    direct = next(r for r in native if r["case"] == largest["case"])
    changed = np.sum(np.sign(matched(native, pool["guided"])) != np.sign(matched(pool["vc"], pool["guided"])))
    lines += ["", f"The absolute difference between the two VC per-hole mean errors had median {np.median(gap):.2f} µm "
              f"and exceeded 10 µm in {(gap > 10).sum()}/540 cases. The largest gap, {gap.max():.2f} µm, was "
              f"`{largest['case']}`: {float(direct['mean_normal_um']):.2f} µm for `villa` and "
              f"{float(largest['mean_normal_um']):.2f} µm for `vc`. Switching between these baselines "
              f"changed the outcome against `guided` on {changed} holes.", "",
              "### Mean N (µm) by shape and target", "",
              "| Group | Holes | `villa` | `vc` | `guided` |", "|:--|--:|--:|--:|--:|"]
    for label in (*LARGE, *(f"{s} w{t:03}" for s, info in SCANS.items() for t in info["test"])):
        values = []
        for method in METHODS:
            part = [r for r in pool[method] if label in (r["kind"], f"{r['scroll']} w{int(r['turn']):03}")]
            values.append(f"{average(part):.2f}")
        lines.append(f"| {label} | {len(part)} | " + " | ".join(values) + " |")
    lines += ["", "### Where guided loses", "",
              "Up to five largest increases in mean N against the direct kernel. Row and column give the "
              "top left of the measured window in the evaluation grid.", "",
              "| Case | Row, column | `villa` | `guided` | Increase (µm) |", "|:--|--:|--:|--:|--:|"]
    d = matched(native, pool["guided"])
    for i in np.argsort(d)[:5]:
        if d[i] >= 0:
            break
        row = pool["guided"][i]
        g = float(row["mean_normal_um"])
        lines.append(f"| `{row['case']}` | {row['row']}, {row['col']} | {g+d[i]:.2f} | {g:.2f} | {-d[i]:.2f} |")
    lines += ["", "### Solver status", ""]
    if "termination" in native[0]:
        counts = Counter(r["termination"] for r in native)
        lines += ["The plain call returns only a count. A separate diagnostic replay logged Ceres summaries "
                  "after the solver returned. The complete output streams had to match byte for byte before "
                  "joining these diagnostics. A usable iterate can still miss convergence.", "",
                  "- Ceres: " + "; ".join(f"`{k}` {n}" for k, n in sorted(counts.items())) + ".",
                  f"- Reported usable: {sum(r['usable'] == '1' for r in native)}/540. "
                  f"Last iteration index 2000: {sum(r['last_iteration'] == '2000' for r in native)}/540."]
    else:
        lines += ["Ceres termination is unavailable in this run; the plain call returns only a count.", ""]
    for method in ("vc", "guided"):
        count = sum(r[method + "_ok"] == "True" for r in pool[method])
        lines.append(f"- `{method}` reported convergence on {count}/540 release fits.")
    if "termination" in native[0]:
        lines += ["", "| Scroll | Ceres converged | No convergence | Other termination | Usable | Median last iteration |",
                  "|:--|--:|--:|--:|--:|--:|"]
        for scroll, sub in group(native, "scroll").items():
            counts = Counter(r["termination"] for r in sub)
            a, b = counts["CONVERGENCE"], counts["NO_CONVERGENCE"]
            step = np.median([int(r["last_iteration"]) for r in sub])
            lines.append(f"| {scroll} | {a} | {b} | {len(sub)-a-b} | "
                         f"{sum(r['usable'] == '1' for r in sub)} | {step:g} |")
        lines += ["", "Mean N (µm) grouped after fitting by Ceres termination. The groups can differ in "
                  "difficulty. Both contribute to the full-sample comparison above.", "",
                  "| Ceres status | Holes | `villa` | `vc` | `guided` | Guided wins over `villa` |",
                  "|:--|--:|--:|--:|--:|--:|"]
        for status, sub in group(native, "termination").items():
            lines.append(f"| `{status}` | {len(sub)} | {average(sub):.2f} | {average(sub, 'vc_mean_normal_um'):.2f} | "
                         f"{average(sub, 'guided_mean_normal_um'):.2f} | "
                         f"{sum(float(r['guided_mean_normal_um']) < float(r['mean_normal_um']) for r in sub)} |")
    return lines


def texture(path, pool):
    rows = read_csv(path / "ct.csv")
    planned = [r["case"] for r in pool["villa"] if r["case"].endswith("_000_square")]
    original = {(r["case"], r["method"]): r for r in read_csv(ROOT / "results/ct_test.csv")}
    by_id = {(r["case"], r["method"]): r for r in rows}
    if len(rows) != 36 or set(by_id) != {(c, m) for c in planned for m in METHODS}:
        raise ValueError("Incomplete CT schedule")
    index = {(r["case"], r["method"]): r for records in pool.values() for r in records}
    for (name, method), row in by_id.items():
        ref = original[name, "guided" if method == "villa" else method]
        signal = int(ref["nonzero_ref_pixels"]) > 0
        if (not (path / "figures" / (name + ".png")).is_file()
                or any(row[k] != ref[k] for k in ("scroll", "pixels", "nonzero_ref_pixels", "section_z", "section_factor"))
                or row["ct_mae_unit"] != "uint8_level" or 2**int(row["ct_level"]) != int(row["section_factor"])
                or not np.isclose(float(row["ct_voxel_um"]), int(row["section_factor"]) * SCANS[row["scroll"]]["pitch_um"])
                or row["status"] != ("ok" if signal else "no_reference_signal")
                or abs(float(row["mean_normal_um"]) - float(index[name, method]["mean_normal_um"])) > .01):
            raise ValueError(f"Different CT sample: {name} {method}")
        for key, tol in (("ct_ncc", .0005), ("ct_ncc_nonzero_ref", .0005), ("ct_mae", .02)):
            if not signal:
                if row[key]:
                    raise ValueError(f"Score reported on a blank CT sample: {name}")
            elif not np.isfinite(float(row[key])) or (method != "villa" and
                    not np.isclose(float(row[key]), float(ref[key]), atol=tol, rtol=0)):
                raise ValueError(f"CT mismatch: {name} {method} {key}")
    lines = ["", "## Fixed CT squares", "",
             "First square on every target. [CT table](ct.csv); select a case for the surface render and fixed-Z XY section. "
             "NCC is Pearson correlation over the five-depth profiles at hidden UV pixels. MAE uses raw 8-bit CT "
             "intensity levels (0–255). Means weight each usable square equally. "
             "PHerc1667 w038 had no reference signal; its geometry remains in the analysis and no square replaces it.", "",
             "| Sample | Usable | NCC `villa` | NCC `vc` | NCC `guided` | MAE `villa` | MAE `vc` | MAE `guided` |",
             "|:--|--:|--:|--:|--:|--:|--:|--:|"]
    for label in ("All", *SCANS, *planned):
        names = [c for c in planned if label in ("All", c, by_id[c, "villa"]["scroll"])]
        usable = [c for c in names if by_id[c, "villa"]["status"] == "ok"]
        values = [f"{average([by_id[c, m] for c in usable], k):.4f}" if usable else "—"
                  for k in ("ct_ncc", "ct_mae") for m in METHODS]
        title = f"[{label}](figures/{label}.png)" if label in planned else label
        lines.append(f"| {title} | {len(usable)}/{len(names)} | " + " | ".join(values) + " |")
    usable = [c for c in planned if by_id[c, "villa"]["status"] == "ok"]
    ncc = sum(float(by_id[c, "guided"]["ct_ncc"]) > float(by_id[c, "villa"]["ct_ncc"]) for c in usable)
    mae = sum(float(by_id[c, "guided"]["ct_mae"]) < float(by_id[c, "villa"]["ct_mae"]) for c in usable)
    pixels = sum(int(by_id[c, "villa"]["pixels"]) for c in usable)
    supported = sum(int(by_id[c, "villa"]["nonzero_ref_pixels"]) for c in usable)
    lines += ["", f"{supported:,} of {pixels:,} hidden UV pixels in the usable squares had at least one "
              f"positive reference sample. Against the direct kernel, `guided` had higher NCC on {ncc}/{len(usable)} usable squares "
              f"and lower intensity MAE on {mae}/{len(usable)}. This is a small fixed set of render comparisons."]
    return lines


def report(path):
    pool = checked(read_csv(path / "cases.csv"), release())
    lines = geometry(pool)
    if (path / "ct.csv").exists():
        lines += texture(path, pool)
    lines += ["", "Released mesh and CT: Vesuvius Challenge and contributors, modified and resampled, "
              "[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). "
              "[Credits and source data](../../repair/DATA.md)."]
    return "\n".join(lines) + "\n"


def fingerprints(path):
    """Check the original release artifacts when a run record is supplied."""
    manifest = path / "run.json"
    if not manifest.exists():
        return
    record = json.loads(manifest.read_text())
    stream = record["streams"]
    if (stream["masked_sha256"] != MASKED_SHA256 or stream["plain_sha256"] != stream["replay_sha256"]
            or record["build"]["adapter_sha256"] != digest(HERE / "bridge.cpp")
            or record["build"]["observer_sha256"] != digest(HERE / "audit.cpp")):
        raise ValueError("Inconsistent run fingerprints")
    files = [path / "cases.csv", path / "ct.csv", path / "summary.md", *(path / "figures").glob("*.png")]
    if record["artifacts"] != {str(p.relative_to(path)): digest(p) for p in files}:
        raise ValueError("Release files differ from run.json")
    log = f"MATCH,{MASKED_SHA256},{stream['plain_sha256']}\n"
    for row in read_csv(path / "cases.csv"):
        log += "CERES," + ",".join(row[k] for k in AUDIT_KEYS) + "\n"
    if sha256(log.encode()).hexdigest() != stream["matched_diagnostics_sha256"]:
        raise ValueError("Published solver fields differ from diagnostic replay")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, nargs="?", default=HERE / "results")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    summary = args.directory / "summary.md"
    rendered = report(args.directory)
    if args.check:
        if summary.read_text() != rendered:
            raise SystemExit("Summary differs from checked input tables")
        fingerprints(args.directory)
        print("Paired tables and summary agree.")
    else:
        summary.write_text(rendered)
