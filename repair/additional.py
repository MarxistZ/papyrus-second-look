"""Summarize secondary measurements with their case denominators."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from summary import LARGE, average, group, measure, split, matched, interval


def results(root):
    def get(name):
        with (root / (name + ".csv")).open() as f:
            return list(csv.DictReader(f))
    measurements = get("holdout")
    crossings = get("crossings")
    naturals = get("natural_crossings")
    native = get("native")
    rendered = get("ct_test")
    if (len(crossings), len(naturals), len(rendered), len(native)) != (5400, 18, 87, 600):
        raise ValueError("Unexpected number of verification results")
    lines = ["# Additional checks", "",
             "The first section uses the CT cases specified in the plan. The triangle veto and the native-pitch experiment were "
             "added separately; none of these changed the primary predictions.", "",
             "## Surface-aligned CT", "",
             "Five samples per hidden UV pixel, compared to the same samples from the released mesh. "
             "NCC is a single Pearson correlation per crop over all five depths and hidden pixels. "
             "MAE is in 8-bit CT intensity levels. Averages here weight each crop equally. No intensity labels or ink model are involved.", ""]
    for kind in ("square", "panel"):
        subset = [r for r in rendered if r["case"].endswith(kind)]
        measurable = [r for r in subset if int(r["nonzero_ref_pixels"]) > 0]
        lines += [f"### {kind.capitalize()}s", "", "| Method | Cases | NCC ↑ | MAE ↓ |",
                  "|:--|--:|--:|--:|"]
        for method, rows in group(measurable, "method").items():
            lines.append(f"| `{method}` | {len(rows)} | {average(rows, 'ct_ncc'):.4f} | {average(rows, 'ct_mae'):.3f} |")
        lines += ["", "| Case (figure) | Elastic midpoint NCC | 50:50 NCC | Proposed NCC | Proposed MAE | Nonzero ref. | Proposed NCC on nonzero ref. |",
                  "|:--|--:|--:|--:|--:|--:|--:|"]
        for name, rows in group(subset, "case").items():
            d = {r["method"]: r for r in rows}
            if int(d["guided"]["nonzero_ref_pixels"]) == 0:
                lines.append(f"| [{name}](figures/{name}.png) | n/a | n/a | n/a | n/a | 0.0% | n/a |")
                continue
            lines.append(f"| [{name}](figures/{name}.png) | {float(d['mid_elastic']['ct_ncc']):.4f} | {float(d['half']['ct_ncc']):.4f} | "
                         f"{float(d['guided']['ct_ncc']):.4f} | {float(d['guided']['ct_mae']):.3f} | "
                         f"{100*int(d['guided']['nonzero_ref_pixels'])/int(d['guided']['pixels']):.1f}% | "
                         f"{float(d['guided']['ct_ncc_nonzero_ref']):.4f} |")
        lines.append("")
    lines += ["One of 12 planned squares (PHerc1667 w038, index 000) had no reference signal at any sample. "
              "It remains in the figure set and geometry analysis; it contributes to neither CT mean. "
              "All 11 usable squares and all three panels are included. "
              "Against the matched midpoint the guided NCC is higher on nine squares and lower on two. "
              "Against the 50:50 blend it is higher on ten and lower on one.", "",
              "The nonzero-reference sensitivity check retains UV sites where at least one of the five reference samples "
              "is positive; a masked scan can otherwise reward an agreement on zero. This restriction was added after "
              "the downloader encountered absent chunks on PHerc1667. See [data provenance](../DATA.md).", ""]
    extra = {r["method"]: r for r in get("ct_extra")}
    case = extra["guided"]["case"]
    lines += [f"**Supplement only:** the [next w038 square](figures/{case}.png) in the same draw (index 005) "
              f"was added after the missing signal was discovered. Its elastic midpoint and guided NCCs are "
              f"{float(extra['mid_elastic']['ct_ncc']):.4f} and {float(extra['guided']['ct_ncc']):.4f}. "
              "This case does not replace the missing observation in the means.", "",
              "## Crossings and final review eligibility", "",
              "A face counts if either triangle has a strict edge-through-interior crossing with a neighboring guide "
              "under any of the four diagonal combinations. Coplanar contacts, grazing and self-intersections are outside "
              "this test. The comparison favors methods that use these guides and does not establish sheet identity.", ""]
    for label, kinds in (("Large openings", LARGE), ("Small openings", ["small"]), ("One-sided panels", ["panel"])):
        test = [r for r in crossings if r["kind"] in kinds]
        by_method = group(test, "method")
        guided = by_method["guided"]
        offered = {r["case"] for r in guided if r["offer"] == "True"}
        selected = [r for r in measurements if r["case"] in offered and r["method"] == "guided"]
        if not selected:
            raise ValueError("No cases for review")
        stats = measure(selected)
        area = sum(float(r["masked_area_cm2"]) for r in guided)
        lines += [f"### {label}", "", f"Total masked area on the reference mesh: **{area:.2f} cm²**. "
                  "This is coverage of the evaluation, not newly unwrapped area.", "",
                  "| Geometry | Cases with a crossing | Affected quads | Unchecked |", "|:--|--:|--:|--:|"]
        for name, rows in by_method.items():
            checked = [r for r in rows if r["cross_any"] != ""]
            anyhit = sum(int(r["cross_any"]) > 0 for r in checked)
            hit = sum(int(r["cross_any"]) for r in checked)
            total = sum(int(r["quads"]) for r in checked)
            lines.append(f"| `{name}` | {anyhit}/{len(checked)} | {hit:,}/{total:,} | {len(rows)-len(checked)} |")
        lines += ["", f"The initial geometric screen allowed {sum(not r['initial_hold'] for r in guided)}/{len(guided)}. "
                  f"With the additional veto, **{len(offered)}/{len(guided)}** remain for human review. "
                  f"On that subset, mean absolute normal error is {stats['normal']:.2f} µm; "
                  f"{stats['bad']:,}/{stats['n']:,} sites still exceed 100 µm, spread over "
                  f"{sum(int(r['over100'])>0 for r in selected)} cases. This is a selected subset.", ""]
        if kinds == LARGE:
            clean = {r["case"] for r in by_method["original"] if r["cross_any"] == "0"}
            lines += ["### Sensitivity to pre-existing crossings", "",
                      "This retrospective stratification uses the hidden geometry. It cannot be a deployment filter.", "",
                      "| Original vs guides | Cases | Eligible | Elastic N | Midpoint elastic N | Guided N |",
                      "|:--|--:|--:|--:|--:|--:|"]
            for title, allowed in (("No detected crossing", clean),
                                   ("Detected crossing", {r["case"] for r in guided} - clean)):
                section = group([r for r in measurements if r["case"] in allowed], "method")
                numbers = " | ".join(f"{average(section[k]):.2f}" for k in ("elastic", "mid_elastic", "guided"))
                lines.append(f"| {title} | {len(allowed)} | {len(allowed & offered)} | {numbers} |")
            lines += ["", "The guided fit has lower mean normal error in both strata, but the unfiltered elastic midpoint "
                      "intersects fewer guide quads overall. Neither the optimization nor a good average distance "
                      "guarantees correct winding order.", ""]
    blend = group(get("blend"), "method")
    guided = split(measurements, LARGE)["guided"]
    alpha = json.loads((root / "blend.json").read_text())["midpoint_weight"]
    lines += ["## Mixing the controls", "",
              "A retrospective check of whether simply averaging the two elastic controls explains the gain. "
              "For each opening combine XYZ of the guide-free fit with the elastic midpoint using the same constant weight. "
              f"The development-only weight on the midpoint is {alpha:.5f}, minimizing equal-hole normal MAE on 72 "
              "large openings via a weighted median. The other mixture has fixed weight 0.5. Neither uses rim correction. "
              "Neither coefficient was selected on the test set. The interval follows the original paired-turn procedure.", "",
              "| Control | Mean N (µm) | Mean XYZ (µm) | Guided gain (µm) | 95% interval | Better / tied / worse for guided |",
              "|:--|--:|--:|--:|--:|--:|"]
    for k, rows in blend.items():
        diff = matched(rows, guided)
        lo, hi = interval(rows, guided)
        lines.append(f"| `{k}` | {average(rows):.2f} | {average(rows, 'mean_xyz_um'):.2f} | {diff.mean():.2f} | "
                     f"[{lo:.2f}, {hi:.2f}] | {(diff>0).sum()} / {(diff==0).sum()} / {(diff<0).sum()} |")
    base = {r["case"]: r for r in blend["half"]}
    worst = sorted(guided, key=lambda r: float(base[r["case"]]["mean_normal_um"]) - float(r["mean_normal_um"]))
    lines += ["", "Five largest losses against the 50:50 blend, all included in the scores:", "",
              "| Case | 50:50 N (µm) | Guided N (µm) | Initial decision |", "|:--|--:|--:|:--|"]
    for r in worst[:5]:
        name = r["case"]
        lines.append(f"| `{name}` | {float(base[name]['mean_normal_um']):.2f} | "
                     f"{float(r['mean_normal_um']):.2f} | {r['hold'] or 'review'} |")
    lines += ["", "## Existing holes on the native targets", "",
              "The [complete survey](existing_holes.csv) found three existing enclosed gaps among the 12 target files. "
              "PHerc0139 w055 (4 sites) and PHerc1667 w032 (130 sites) failed the geometric screen. "
              "PHerc0172 w068 had [one absent point](figures/existing.png). It passed the review checks, "
              "but its position is unknown and the plate is only 0.14 µm away. The deliberate masking experiment "
              "cannot be taken as a measured improvement on naturally occurring openings.", "",
              "## Existing order conflicts on development turns", "",
              "No hidden reference. The affected-quad count uses the same guides as the repair and is only a consistency check. "
              "The cases were selected for disagreement. Every proposed change could put the chart on the wrong layer.", "",
              "| Case | Published | Thin plate | Elastic midpoint | Guided | Review |", "|:--|--:|--:|--:|--:|:--|"]
    for name, rows in group(naturals, "case").items():
        d = {r["method"]: r for r in rows}
        values = [d[k]["cross_any"] for k in ("original", "plate", "mid_elastic", "guided")]
        lines.append(f"| [{name}](figures/{name}.png) | " + " | ".join(values) +
                     (" | inspect |" if d["guided"]["offer"] == "True" else " | hold |"))
    lines += ["", "The second w048 example (Z=4718) passes the triangle check but can still move to a different "
              "bright sheet. A local chart can be internally consistent while a guide is wrong. Do not accept a proposal "
              "solely because the script will write it.", "",
              "## Native-resolution stress test", "",
              "After the main evaluation, 25 more 39 × 39 omissions per PHerc1667 target were sampled outside every "
              "primary window. The target and both guides retain the native 20-voxel (47.98 µm) pitch; openings are "
              "about 1.87 mm across. These are the same turns and a different physical scale. They are not an additional blind scroll.", "",
              "| Method | Mean N (µm) | Mean XYZ (µm) | >100 µm |", "|:--|--:|--:|--:|"]
    for name, rows in split(native, ["native39"]).items():
        s = measure(rows)
        lines.append(f"| `{name}` | {s['normal']:.2f} | {s['xyz']:.2f} | {s['bad']:,}/{s['n']:,} |")
    native_fit = [r for r in native if r["method"] == "guided"]
    lines += ["", f"The guide-free elastic model wins on this native-pitch test. "
              f"Of 100 cases, {sum(r['guided_ok'] != 'True' for r in native_fit)} guided, "
              f"{sum(r['elastic_ok'] != 'True' for r in native_fit)} guide-free elastic and "
              f"{sum(r['mid_elastic_ok'] != 'True' for r in native_fit)} midpoint fits did not converge; "
              "all estimates are included. Prefer the coarser physical regime used by the primary experiment.", "",
              "The area estimate apportions each reference quad's area equally to its four corners, using "
              "the NW–SE diagonal. Unobserved quads beyond the free edge of a panel are omitted."]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    arg = parser.parse_args()
    (arg.results / "additional.md").write_text(results(arg.results))
