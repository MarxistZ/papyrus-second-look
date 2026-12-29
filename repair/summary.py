"""Compute paired statistics from the complete, unfiltered per-hole CSV."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path

import numpy as np

from download import SCANS
from sampling import shape

ORDER = ["hermite", "plate", "vc", "elastic", "midpoint", "offset", "mid_elastic", "guided"]
LARGE = ["square", "strip", "oblique"]


def average(rows, column="mean_normal_um"):
    return float(np.mean([float(r[column]) for r in rows]))


def group(rows, col):
    result = defaultdict(list)
    for r in rows:
        result[r[col]].append(r)
    return result


def measure(rows):
    n = sum(int(r["n"]) for r in rows)
    return {"normal": average(rows), "xyz": average(rows, "mean_xyz_um"),
            "p95": average(rows, "p95_normal_um"),
            "bad": sum(int(r["over100"]) for r in rows), "n": n,
            "flips": sum(int(r["flips_ref"]) > 0 for r in rows)}


def split(rows, kinds):
    by_method = group([r for r in rows if r["kind"] in kinds], "method")
    return {k: v for k in ORDER if (v := by_method.get(k))}


def interval(a, b):
    """Resample target turns within each fixed scroll. Pair all methods."""
    def turn_means(rows):
        batch = {}
        for scroll, specimen in group(rows, "scroll").items():
            turns = group(specimen, "turn")
            batch[scroll] = [average(turns[t]) for t in sorted(turns)]
        return np.array([batch[s] for s in sorted(batch)])
    x, y = turn_means(a), turn_means(b)
    rng = np.random.default_rng(9122612)
    indices = rng.integers(x.shape[1], size=(20000, *x.shape))
    specimen = np.arange(len(x))[None, :, None]
    gain = (x-y)[specimen, indices].mean(axis=(1, 2))
    return np.quantile(gain, [.025, .975])


def matched(a, b):
    dic = {r["case"]: float(r["mean_normal_um"]) for r in a}
    if len(dic) != len(b) or set(dic) != {r["case"] for r in b}:
        raise ValueError("Unpaired samples")
    return np.array([dic[r["case"]] - float(r["mean_normal_um"]) for r in b])


def validate(rows):
    by_case = group(rows, "case")
    if len(by_case) != 900:
        raise ValueError("Incomplete holdout")
    for key, records in by_case.items():
        kind = records[0]["kind"]
        expected = ORDER if kind != "panel" else [m for m in ORDER if m not in ("vc", "hermite")]
        if sorted(r["method"] for r in records) != sorted(expected):
            raise ValueError(key)
        if any(int(r["n"]) != shape(kind).sum() for r in records):
            raise ValueError("Unmatched masks")
    votes = Counter((r["scroll"], int(r["turn"]), r["kind"]) for r in rows if r["method"] == "guided")
    assert len(votes) == 60 and set(votes.values()) == {15}
    for scroll, turn, _ in votes:
        assert turn in SCANS[scroll]["test"]


def summarize(rows):
    validate(rows)
    main = split(rows, LARGE)
    closest = min((m for m in main if m != "guided"), key=lambda m: average(main[m]))
    lines = ["# Complete held-out geometry results", "",
             "All estimates are included, even if export is held or an optimizer stops at its iteration cap. "
             "Mean N and mean XYZ are equal-hole means in µm; p95 is the mean of the per-hole 95th percentiles of absolute normal error. "
             "The >100 column counts individual vertices. Flips counts crops with at least one reversed triangle relative to the released chart, testing both quad diagonals.",
             "", "Risk checks here are the original screen fixed before evaluation. The command-line exporter also "
             "vetoes explicit intersections with the guides. See [additional checks](additional.md) for final eligibility for review.", ""]
    for title, kinds in [("Primary: large interior holes", LARGE), ("Small interior holes", ["small"]),
                         ("One-sided panels", ["panel"])]:
        selected = split(rows, kinds)
        guided = selected["guided"]
        n = measure(guided)["n"]
        lines += ["## " + title, "", f"{len(guided)} cases, {n:,} withheld vertices.", "",
                  "| Method | Mean N | Mean XYZ | p95 N | >100 µm | Rate | Flips |",
                  "|:--|--:|--:|--:|--:|--:|--:|"]
        for name, observations in selected.items():
            q = measure(observations)
            lines.append(f"| `{name}` | {q['normal']:.2f} | {q['xyz']:.2f} | {q['p95']:.2f} | "
                         f"{q['bad']:,} | {100*q['bad']/n:.2f}% | {q['flips']} |")
        lines += ["", "### Risk checks", ""]
        for held, label in [(False, "Review candidates"), (True, "Held back")]:
            subset = [r for r in guided if bool(r["hold"]) == held]
            if subset:
                stats = measure(subset)
                lines.append(f"- {label}: {len(subset)}/{len(guided)}; mean N {stats['normal']:.2f} µm; "
                             f"{stats['bad']:,} of {stats['n']:,} vertices >100 µm; "
                             f"{sum(int(r['over100']) > 0 for r in subset)} cases with at least one such error.")
        lines.append("")
    lines += ["## Paired changes on the primary pool", "",
              "Positive Δ favors the rim correction. Descriptive 95% percentiles from 20,000 paired resamples "
              "of four target turns within each of the three fixed specimens. No adjustment for selecting "
              "the best observed alternative. Wins and losses compare unrounded per-case means as stored to eight decimal places.", "",
              "| Against | Δ µm | 95% interval | Relative gain | Wins / ties / losses |",
              "|:--|--:|--:|--:|--:|"]
    for name, observations in main.items():
        if name == "guided":
            continue
        delta = matched(observations, main["guided"])
        lo, hi = interval(observations, main["guided"])
        lines.append(f"| `{name}` | {delta.mean():.2f} | [{lo:.2f}, {hi:.2f}] | "
                     f"{100 * delta.mean()/average(observations):.1f}% | "
                     f"{(delta>0).sum()} / {(delta==0).sum()} / {(delta<0).sum()} |")
    lines += ["", "## Breakdown: mean normal error (µm)", "",
              "| Group | " + " | ".join(f"`{m}`" for m in ORDER) + " |",
              "|:--|" + "--:|" * len(ORDER)]
    pool = [r for r in rows if r["kind"] in LARGE]
    for subsets in [group(pool, "scroll"), group(pool, "kind"),
                    group([{**r, "turn_id": r["scroll"] + " w" + r["turn"].zfill(3)} for r in pool], "turn_id")]:
        for title, records in subsets.items():
            methods = group(records, "method")
            lines.append(f"| {title} | " + " | ".join(f"{average(methods[m]):.2f}" for m in ORDER) + " |")
    lines += ["", f"## Where it loses against `{closest}`", "",
              "Five largest mean normal-error increases among all primary cases. The location is the upper-left "
              "corner of the window including its collar, on the evaluation grid.", "",
              "| Case | Row, column | Baseline | Guided | Initial screen |",
              "|:--|--:|--:|--:|:--|"]
    delta = matched(main[closest], main["guided"])
    for index in np.argsort(delta)[:5]:
        r = main["guided"][index]
        e = float(r["mean_normal_um"])
        lines.append(f"| `{r['case']}` | {r['row']}, {r['col']} | {e + delta[index]:.2f} | "
                     f"{e:.2f} | {r['hold'] or 'review'} |")
    lines += ["", "## Solver status", ""]
    for name, observations in group(rows, "method").items():
        if name in ("guided", "elastic", "mid_elastic", "vc"):
            counts = Counter(r[name + "_ok"] for r in observations)
            lines.append(f"- `{name}`: {counts['True']}/{len(observations)} converged; "
                         f"{counts['False']} stopped without reporting convergence.")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.source.open() as f:
        args.output.write_text(summarize(list(csv.DictReader(f))))
