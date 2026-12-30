"""Try the three preselected, already traced layer conflicts on PHerc0139."""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from inspect_gap import ROOT, process
from review_stack import bounds, candidate, guide_sections, mask_block, render
from ct import Crop, SHAPE, jobs
from download import SCANS, digest, fetch_all, folder, mesh_jobs
from regions import NATURAL

SCROLL = "PHerc0139"
# Same Z as the original comparison. Snap the XY centre to the nearest
# 128-voxel boundaries to keep the display within four existing CT objects.
REGION = bounds(SHAPE[SCROLL], (4352, 2688, 4718))
EXPECTED = [(36, 1, 70, 44, "HOLD"), (48, 1, 199, 54, "HOLD"), (48, 2, 62, 0, "REVIEW")]


def inputs(cache, fetch):
    keys = set(product(*(range(s.start//128, (s.stop-1)//128+1) for s in REGION)))
    requests = list(mesh_jobs(cache, "dev")) + list(jobs(cache, SCROLL, keys))
    if len(keys) != 4 or len(requests) != 28:
        raise ValueError("Unexpected example input set")
    if fetch:
        fetch_all(requests, cache)
    manifest = json.loads((ROOT/"repair/sha256.json").read_text())
    for key, path, _ in requests:
        if path.is_symlink() or cache not in path.resolve().parents or digest(path) != manifest[key]:
            raise ValueError(f"Unexpected example input: {key}")
    return keys


def demo(cache, dest, fetch=False):
    cache, dest = Path(cache).resolve(), Path(dest)
    if (dest.exists() or dest.is_symlink() or not dest.parent.is_dir()
            or cache in dest.resolve().parents or dest.resolve() in (cache, *cache.parents)):
        raise ValueError("Choose a new folder outside the example cache")
    keys = inputs(cache, fetch)
    summary = []
    with TemporaryDirectory(dir=dest.parent) as tmp:
        work = Path(tmp)/"trial"
        work.mkdir()
        for (t, box), (turn, rank, before, after, status) in zip(NATURAL, EXPECTED, strict=True):
            paths = [folder(cache, SCROLL, n) for n in (t, t-1, t+1)]
            out = work/f"w{t:03}-rank{rank}"
            result = process(*paths, None, SHAPE[SCROLL], SCANS[SCROLL]["pitch_um"], out, conflict=rank)
            observed = result["previous_guide_intersections"]
            if (t != turn or result["box_rc_hw"] != list(box) or result["status"] != status
                    or observed["cross_any"] != before or result["cross_any"] != after
                    or result["written"] != (status == "REVIEW")):
                raise ValueError("Unexpected fit, crossing count or decision in " + out.name)
            summary.append(dict(turn=t, rank=rank, box_rc_hw=box, original=before, proposed=after,
                                quads=observed["quads"], status=status, reason=result["hold"]))
            if status == "HOLD":
                if list(out.iterdir()) != [out/"review.json"]:
                    raise ValueError("Held chart was exported")
                continue
            report, _ = candidate(out)
            if report["priority"]["status"] != "UNRANKED" or report["changed_sites"] != 360:
                raise ValueError("Unexpected priority or number of changes")
            flags = mask_block(out, report, REGION)
            flags |= guide_sections(paths[1:], report, REGION)
            if not all((flags & k).any(axis=(1, 2)).all() for k in (1, 2, 64, 128)):
                raise ValueError("A sheet is missing from the displayed region")
            crop = Crop(cache, SCROLL, keys)
            part = tuple(slice(s.start-128*i, s.stop-128*i) for s, i in zip(REGION, crop.offset))
            raw = crop.volume[part]
            if not np.any(raw):
                raise ValueError("No CT signal in the display")
            render(work/"PHerc0139-w048.html", report, REGION, raw, flags, conflict=True)
        (work/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        work.rename(dest)
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("conflict-cache"))
    p.add_argument("--out", type=Path, default=Path("conflict-example"))
    p.add_argument("--fetch", action="store_true", help="Fetch the 16.4 MB public inputs")
    args = p.parse_args()
    try:
        print(json.dumps(demo(args.cache, args.out, args.fetch), indent=2))
    except (OSError, ValueError, ArithmeticError, RuntimeError) as exc:
        p.error(str(exc))
