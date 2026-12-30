"""Prioritize offered scroll repairs for inspection. Never changes a review decision."""
import argparse
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
FEATURES = (
    "log sites", "log iterations", "log pitch scale", "short-edge distortion",
    "long-edge distortion", "angle change", "weak inner support", "weak rim support",
    "missing inner bracket", "missing rim bracket", "outside guides",
)


def features(row):
    def number(key, low=0., high=1.):
        v = float(row[key])
        if not math.isfinite(v) or not low <= v <= high:
            raise ValueError(f"Invalid {key}")
        return v
    return (
        math.log(number("sites", 1, 1800)),
        math.log1p(number("guided_nit", 0, 1e6)),
        math.log(number("pitch_scale", 1e-9, 1e6)),
        abs(math.log(max(1e-8, number("min_edge", 0, 1e6)))),
        abs(math.log(max(1e-8, number("max_edge", 0, 1e6)))),
        math.sqrt(max(0., 1-number("min_cos", -1.000001, 1.000001))),
        1-number("guide_support"), 1-number("rim_support"),
        1-number("bracket_fill"), 1-number("bracket_rim"), number("outside"),
    )


def score(model, xs):
    if list(FEATURES) != model["features"] or len(xs) != len(FEATURES):
        raise ValueError("Incompatible feature specification")
    contributions = []
    for i, value in enumerate(xs):
        z = (value - model["mean"][i]) / model["scale"][i]
        contributions.append(max(-4., min(4., z)) * model["coef"][i])
    raw = model["intercept"] + math.fsum(contributions)
    return raw, contributions


def inspect(model, record):
    if record.get("status") == "HOLD" or record.get("hold"):
        return {"status": "HOLD", "reason": record.get("hold") or "original veto"}
    if (record.get("status") != "REVIEW" or record.get("panel") is not False or "ct" in record
            or record.get("refit")
            or record.get("guided_ok") is not True or record.get("cross_any") != 0
            or record.get("target_intersections", {}).get("cross_any") != 0
            or record.get("patch_cross_any") != 0
            or not 341 <= record.get("sites", 0) <= 529):
        return {"status": "UNRANKED", "reason": "Missing checks, CT fit, refit, panel or outside studied size range"}
    xs = features(record)
    raw, contributions = score(model, xs)
    ordered = sorted(zip(FEATURES, contributions), key=lambda x: -x[1])
    return {"status": "REVIEW", "priority_logit": round(raw, 6),
            "positive_terms": [[k, round(v, 4)] for k, v in ordered if v > 0][:3],
            "outside_training_range": [k for k, x, a, b in zip(FEATURES, xs, model["min"], model["max"])
                                       if x < a or x > b],
            "instruction": "Inspect against adjacent raw CT slices. A ranking cannot approve a repair."}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reports", type=Path, nargs="+", help="JSON outputs from repair.py dry runs")
    p.add_argument("--model", type=Path, default=HERE/"model.json")
    p.add_argument("--step-um", type=float, required=True,
                   help="Nominal mesh step in micrometres, not CT voxel pitch")
    args = p.parse_args()
    if not 143.9 <= args.step_um <= 187.3:
        p.error("Unstudied spacing; use ordinary manual review")
    model = json.loads(args.model.read_text())
    result = []
    for path in args.reports:
        record = json.loads(path.read_text())
        result.append({"input": path.name, **inspect(model, record)})
    result.sort(key=lambda x: (-x.get("priority_logit", -math.inf), x["input"]))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
