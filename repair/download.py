"""Read-only public mesh/CT fetcher. No account, repo checkout or cloud client."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import http.client
import json
from pathlib import Path
import re
import threading
import urllib.error
import urllib.request
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parent
SCANS = json.loads((ROOT / "scans.json").read_text())
URL = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
NAMES = ("meta.json", "x.tif", "y.tif", "z.tif")
LOCK = threading.Lock()


def omitted_chunk(key, opener):
    """Confirm the absence of a raw PHerc1667 block; Zarr v2 fill_value is 0."""
    if not key.startswith(SCANS["PHerc1667"]["ct"] + "2/"):
        return False
    with opener.open(URL + "?list-type=2&max-keys=15&prefix=" + key, timeout=30) as listing:
        info = ElementTree.fromstring(listing.read(60_000))
    return (info.findtext("{*}Prefix") == key and info.findtext("{*}IsTruncated") == "false" and
            key not in [node.text for node in info.findall(".//{*}Key")])


def folder(cache, scroll, turn):
    return Path(cache) / scroll / f"w{turn:03}.tifxyz"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch_all(requests, cache, budget=2_650_000_000):
    """Bound all per-object and total sizes, verify content against a frozen manifest."""
    hashes_file = ROOT / "sha256.json"
    hashes = json.loads(hashes_file.read_text())
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    used = sum(p.stat().st_size for p in cache.rglob("*") if p.is_file())
    current = {}

    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, *args, **kwargs):
            raise ValueError("Unexpected redirect")

    def get(job):
        nonlocal used
        key, path, limit = job
        if not re.fullmatch(r"PHerc(?:0139|0172|1667)/(?:segments|volumes)/[A-Za-z0-9._/-]+", key) or ".." in key:
            raise ValueError(key)
        if key not in hashes:
            raise ValueError("Missing digest: " + key)
        if path.exists():
            h = digest(path)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            partial = path.with_name(path.name + ".partial")
            for attempt in range(3):
                try:
                    with urllib.request.build_opener(NoRedirect()).open(URL + key, timeout=60) as response:
                        size = int(response.headers.get("Content-Length", limit))
                        if size < 1 or size > limit:
                            raise ValueError((key, size))
                        with LOCK:
                            if used + size > budget:
                                raise ValueError(f"Cache budget exceeded at {used} bytes")
                            used += size
                        data = response.read(size + 1)
                        if (len(data) > size or not data or
                                ("Content-Length" in response.headers and len(data) != size) or
                                ("/volumes/" in key and len(data) != 128**3)):
                            raise OSError(f"Truncated response: {key} ({len(data)}/{size})")
                        break
                except urllib.error.HTTPError as error:
                    if error.code == 404 and omitted_chunk(key, urllib.request.build_opener(NoRedirect())):
                        with LOCK:
                            if used + limit > budget:
                                raise ValueError("Insufficient space for missing Zarr chunk")
                            used += limit
                        print("Zarr fill_value=0 (confirmed absent):", key, flush=True)
                        data = bytes(limit)
                        break
                    if attempt == 2 or error.code not in (408, 429, 500, 502, 503, 504):
                        raise
                except (OSError, http.client.IncompleteRead):
                    if attempt == 2:
                        raise
            h = hashlib.sha256(data).hexdigest()
            if h == hashes[key]:
                partial.write_bytes(data)
                partial.replace(path)
        if h != hashes[key]:
            raise ValueError("Content changed: " + key)
        return key, h

    jobs = list(dict.fromkeys(requests))
    with ThreadPoolExecutor(max_workers=2) as pool:
        for i, (key, h) in enumerate(pool.map(get, jobs), 1):
            current[key] = h
            if i % 24 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} objects; cache + pending {used / 1e6:.1f} MB", flush=True)
    return current


def mesh_jobs(cache, split):
    for scroll, info in SCANS.items():
        turns = sorted({t + k for s in ("dev", "test") if split in (s, "all")
                        for t in info[s] for k in (-1, 0, 1)})
        for w in turns:
            for name in NAMES:
                yield info["meshes"][str(w)] + name, folder(cache, scroll, w) / name, 20_000 if name.endswith("json") else 24_000_000


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--split", choices=["dev", "test", "all"], default="all")
    args = parser.parse_args()
    fetch_all(mesh_jobs(args.cache, args.split), args.cache)
