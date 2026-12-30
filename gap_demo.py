"""Read a released chart with four absent sites. Fit twice and inspect it in CT."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile

from inspect_gap import process
from review_stack import candidate, local
from ct import SHAPE
from download import SCANS, digest, fetch_all, folder, mesh_jobs
from fresh_data import acquire, mesh_files
from mesh import read, valid
from real_extra import REQUEST_SHA, SCAN_SHA, cohort
from real_extra_data import DATA, Reader, charts, objects, safe_path, store

SC = "PHerc0172"
NAME = "PHerc0172_w070_s1_r221_c38_inside"
BOX = (221, 38, 10, 10)
CENTER = (2560, 4608, 9335)


def inputs(cache, fetch):
    if digest(DATA/"requests.json") != REQUEST_SHA or digest(DATA/"scan-sha256.json") != SCAN_SHA:
        raise ValueError("Changed example inputs")
    target, lower, upper = [folder(cache, SC, t) for t in (70, 69, 71)]
    old = [item for item in mesh_jobs(cache, "test") if item[1].parent == lower]
    newer = {key for key, path, _ in mesh_files(cache) if path.parent in (target, upper)}
    if len(old) != 4 or len(newer) != 8:
        raise ValueError("Unexpected chart inputs")
    for _, path, _ in old:
        safe_path(cache, path)
    if fetch:
        fetch_all(old, cache)
    acquire(cache, "mesh", subset=newer, fetch=fetch)
    # Verify the three charts and all nine blocks even for a pre-existing cache.
    request = json.loads((DATA/"requests.json").read_text())
    selection = [w for w in cohort(request) if w.name == NAME]
    if len(selection) != 1:
        raise ValueError("Missing example")
    charts(selection, cache, cache)
    keys = set(request["cases"][NAME]["zyx"])
    pins = json.loads((DATA/"scan-sha256.json").read_text())
    reader = Reader() if fetch else None
    n = 0
    for sc, coord, key, dest in objects(cache, request):
        if sc != SC or (coord is not None and "/".join(map(str, coord)) not in keys):
            continue
        safe_path(cache, dest)
        if reader and not dest.exists():
            data, absent = reader.read(sc, key, coord)
            if absent or sha256(data).hexdigest() != pins["sha256"][key]:
                raise ValueError("Unexpected CT input: "+key)
            store(cache, dest, data)
        if not dest.is_file() or digest(dest) != pins["sha256"][key]:
            raise ValueError("Wrong or missing CT object: "+key)
        n += 1
    if n != 10:
        raise ValueError("Expected nine CT blocks and one array description")
    return (target, lower, upper), cache/"ct"/SC/"0"


def demo(cache, out, fetch=False):
    cache, out = Path(cache).resolve(), Path(out)
    if (out.exists() or out.is_symlink() or not out.parent.is_dir()
            or cache in out.resolve().parents or out.resolve() in (cache, *cache.parents)):
        raise ValueError("Choose a new folder separate from the cache")
    paths, ct = inputs(cache, fetch)
    original = read(paths[0])[0]
    selected = np.zeros(original.shape[:2], dtype=bool)
    selected[225:227, 42:44] = True
    if not np.all(original[selected] == -1):
        raise ValueError("The released chart no longer has this gap")
    pitch = SCANS[SC]["pitch_um"]
    with TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp)/"example"
        root.mkdir()
        fitted = []
        for name, volume in (("geometry", None), ("refined", ct)):
            dest = root/name
            result = process(*paths, BOX, SHAPE[SC], pitch, dest, ct=volume)
            if result["status"] != "REVIEW" or result["changed_sites"] != 4:
                raise ValueError("Example no longer passes all checks")
            report, _ = candidate(dest)
            xyz = np.stack([tifffile.imread(dest/"review.tifxyz"/f"{a}.tif") for a in "xyz"], -1)
            np.testing.assert_array_equal(original[~selected].view("u4"), xyz[~selected].view("u4"))
            if not valid(xyz[selected]).all():
                raise ValueError("Missing proposal coordinates")
            fitted.append(xyz[selected])
        delta = np.linalg.norm(fitted[1].astype(float)-fitted[0], axis=1)*pitch
        summary = dict(case=NAME, absent=4, fixed=int((~selected).sum()), blocks=report["ct"]["ct_chunks"],
                       mean_update_um=float(delta.mean()), maximum_update_um=float(delta.max()))
        if (summary["blocks"] != 9 or abs(delta.mean()-6.2193) > .01 or abs(delta.max()-12.3771) > .01):
            raise ValueError("CT measurements differ from the recorded trial")
        (root/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
        local(root/"refined", ct, CENTER, root/"PHerc0172-w070.html", paths[1:], opening=summary)
        if out.exists() or out.is_symlink():
            raise FileExistsError(out)
        root.rename(out)
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("actual-cache"))
    p.add_argument("--out", type=Path, default=Path("actual-example"))
    p.add_argument("--fetch", action="store_true", help="Allow a pinned 39 MB download")
    args = p.parse_args()
    try:
        print(json.dumps(demo(args.cache, args.out, args.fetch), indent=2))
    except (OSError, ValueError, RuntimeError, ArithmeticError) as exc:
        p.error(str(exc))
