"""Bounded HTTPS downloads for an entirely separate, hash-locked CT cohort."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import sys
from tempfile import NamedTemporaryFile
import threading
import urllib.error
import urllib.request
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parent
REPAIR = ROOT.parent / "repair"
sys.path.insert(0, str(REPAIR))
from download import SCANS, NAMES, URL, folder, omitted_chunk, digest
from ct import jobs as ct_jobs

SELECTED = json.loads((ROOT / "triplets.json").read_text())
CAP = 1_180_000_000
LOCK = threading.Lock()


def mesh_files(cache, selected=SELECTED):
    for scroll, spec in selected.items():
        if spec["volume"] != SCANS[scroll]["volume"]:
            raise ValueError("Wrong volume")
        for turn, prefix in spec["meshes"].items():
            if turn in SCANS[scroll]["meshes"]:
                raise ValueError("Old chart reused")
            for name in NAMES:
                yield (prefix + name, folder(cache, scroll, int(turn)) / name,
                       20000 if name.endswith(".json") else 36_000_000)


def all_files(cache, phase, directory=ROOT, selected=SELECTED):
    if phase == "mesh":
        yield from mesh_files(cache, selected)
    elif phase == "scan":
        for sc, chunks in json.loads((directory/"chunks.json").read_text()).items():
            yield from ct_jobs(cache, sc, chunks)
    else:
        raise ValueError(phase)


class DirectOnly(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        raise ValueError("Unexpected redirect")


def absent_block(key, opener):
    """Used only after a 404, only for pinned sparse public Zarr levels."""
    prefix = SCANS["PHerc0172"]["ct"]+"0/"
    if not key.startswith(prefix):
        return omitted_chunk(key, opener)
    if not re.fullmatch(r"\d+/\d+/\d+", key[len(prefix):]):
        return False
    with opener.open(URL + prefix + ".zarray", timeout=30) as response:
        raw = response.read(16_384)
    if hashlib.sha256(raw).hexdigest() != "b6cb055e8e6e1b828ecaab2d753b7d895187b4d3daf1465f5aaa2eeb408eaf3c":
        raise ValueError("PHerc0172 level-zero metadata changed")
    data = json.loads(raw)
    if data["fill_value"] != 0 or data["compressor"] is not None or data["chunks"] != [128]*3:
        raise ValueError("Incompatible sparse block")
    with opener.open(URL+"?list-type=2&max-keys=15&prefix="+key, timeout=30) as response:
        info = ElementTree.fromstring(response.read(60_000))
    return (info.findtext("{*}Prefix") == key and info.findtext("{*}IsTruncated") == "false"
            and key not in [node.text for node in info.findall(".//{*}Key")])


def acquire(cache, phase, *, fetch=False, record=False, directory=ROOT, selected=SELECTED,
            cap=CAP, subset=None):
    cache = cache.resolve()
    path = directory/f"{phase}-sha256.json"
    if record and path.exists():
        raise ValueError("Refusing to replace a recorded digest manifest")
    manifest = {} if record else json.loads(path.read_text())
    jobs = list(all_files(cache, phase, directory, selected))
    if not record and set(manifest) != {k for k, _, _ in jobs}:
        raise ValueError("Job list differs from original manifest")
    if subset is not None:
        if record or not subset or not set(subset).issubset(manifest):
            raise ValueError("Subset must be part of a frozen manifest")
        jobs = [job for job in jobs if job[0] in subset]
    used = sum(p.stat().st_size for p in cache.rglob("*") if p.is_file())
    if used > cap or (phase == "scan" and sum(n for _, f, n in jobs if not f.exists()) + used > cap):
        raise ValueError(f"Budget exceeded: {used} existing bytes; {len(jobs)} requests")
    empty = []

    def download(job):
        nonlocal used
        key, dest, limit = job
        if (not re.fullmatch(r"PHerc(?:0139|0172|1667)/(?:segments|volumes)/[A-Za-z0-9._/-]+", key)
                or ".." in key or cache not in dest.resolve().parents or dest.is_symlink()):
            raise ValueError("Unexpected path")
        if dest.exists():
            sha = digest(dest)
        else:
            if not fetch:
                raise FileNotFoundError(dest)
            opener = urllib.request.build_opener(DirectOnly())
            for attempt in range(3):
                try:
                    with opener.open(URL+key, timeout=42) as req:
                        size = int(req.headers["Content-Length"])
                        if not 0 < size <= limit or (phase == "scan" and size != limit):
                            raise ValueError((key, size))
                        data = req.read(size + 1)
                        if len(data) != size:
                            raise OSError("Truncated object")
                    break
                except urllib.error.HTTPError as err:
                    if phase == "scan" and err.code == 404 and absent_block(key, opener):
                        data = bytes(limit)
                        empty.append(key)
                        break
                    if err.code not in (408, 429, 500, 502, 503, 504) or attempt == 2:
                        raise
                except (OSError, http.client.IncompleteRead):
                    if attempt == 2:
                        raise
            sha = hashlib.sha256(data).hexdigest()
            if not record and sha != manifest[key]:
                raise ValueError("Source changed: "+key)
            with LOCK:
                used += len(data)
                if used > cap:
                    raise ValueError("Budget exceeded")
            dest.parent.mkdir(parents=True, exist_ok=True)
            # Publish only complete objects; never replace a cache entry.
            with NamedTemporaryFile(dir=dest.parent) as part:
                part.write(data)
                part.flush()
                os.link(part.name, dest)
        if not record and sha != manifest[key]:
            raise ValueError("Wrong input digest: "+key)
        return key, sha

    checked = {}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i, (key, sha) in enumerate(pool.map(download, jobs), 1):
            checked[key] = sha
            if i % 60 == 0 or i == len(jobs):
                print(phase, i, "/", len(jobs), "files; total bytes", used, flush=True)
    if len(checked) != len(jobs):
        raise ValueError("Duplicate key")
    if record:
        with path.open("x") as f:
            json.dump(checked, f, sort_keys=True, indent=2)
            f.write("\n")
    for k in sorted(empty):
        print("Verified sparse fill", k)
    return checked


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--phase", choices=("mesh", "scan"), required=True)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--record", action="store_true", help="Development only: initialize a new manifest")
    opt = p.parse_args()
    acquire(opt.cache, opt.phase, fetch=opt.fetch, record=opt.record)
