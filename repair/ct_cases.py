"""Make the fixed CT set, after geometry fitting. Run with --fetch once."""
from __future__ import annotations

import argparse
from pathlib import Path

from benchmark import compare, write_csv
from ct import Crop, compare_texture, jobs
from download import fetch_all
from regions import cases
from sampling import load_triplet, sample
from sections import Section, required_chunks
from verify_output import indices
from crossings import count_crossings


def worklist(cache, split):
    if split == "extra":
        # The planned w038 square was in the zero-filled mask. Retain it, and
        # separately report the next square in the identical sampling order.
        target, step, guides = load_triplet(cache, "PHerc1667", 38)
        extra = list(sample(target, step, "PHerc1667", 38, count=6))[-1]
        yield extra, guides
    else:
        yield from cases(cache, split)


def prepare(cache, split):
    for case, guides in worklist(cache, split):
        pred, log = compare(case.source, case.missing, case.step, guides)
        subset = {k: pred[k] for k in ("plate", "elastic", "mid_elastic", "vc", "guided") if k in pred}
        subset["half"] = .5 * pred["elastic"] + .5 * pred["mid_elastic"]
        section = Section(case)
        chunks = required_chunks(case, [case.xyz, *subset.values()], section)
        yield case, subset, log, section, chunks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--split", choices=["natural", "test", "extra"], required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--plan", action="store_true")
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    rows, requests = [], set()
    prepared = list(prepare(args.cache, args.split))
    for case, subset, log, section, chunks in prepared:
        requests.update(jobs(args.cache, case.scroll, chunks))
        print(case.name, len(chunks), "chunks", flush=True)
    print(f"{len(requests)} chunks; {len(requests)*128**3/1e6:.1f} MB", flush=True)
    if args.plan:
        return
    if args.fetch:
        fetch_all(sorted(requests), args.cache)
    from figures import render
    for case, subset, log, section, chunks in prepared:
        if not log["hold"]:
            neighbors = indices(args.cache, case.scroll, case.turn, case.step)
            counts = count_crossings(subset["guided"], case.missing, neighbors)
            if counts["cross_any"]:
                log["hold"] = "triangle intersects a guide"
            del neighbors
        crop = Crop(args.cache, case.scroll, chunks)
        for name, pred in subset.items():
            record = {"case": case.name, "scroll": case.scroll, "method": name,
                      "section_z": section.z, "section_factor": section.factor, "hold": log["hold"]}
            if args.split != "natural":
                record.update(compare_texture(crop, case.xyz, pred, case.missing, case.step))
            rows.append(record)
        render(case, subset, log, section, crop, args.out)
        del crop
    write_csv(args.out / f"ct_{args.split}.csv", rows)


if __name__ == "__main__":
    main()
