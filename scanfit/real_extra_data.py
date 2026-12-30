# SPDX-License-Identifier: MIT
"""Bounded, single-reader CT access for REAL_EXTRA.md. Offline by default."""
from __future__ import annotations

from hashlib import sha256
import http.client
import json
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from types import SimpleNamespace
import urllib.error
import urllib.request
from xml.etree import ElementTree

from fresh_data import DirectOnly, REPAIR, ROOT, SELECTED
from ct import CHUNK, LEVEL, SHAPE, jobs
from download import NAMES, SCANS, URL, digest, folder

HERE = Path(__file__).resolve().parent
DATA = HERE / "real-extra"
BLOCK = 128**3
CAP = 650 * 2**20
BUCKET = "vesuvius-challenge-open-data"
PREFIX = {
    "PHerc0172": "PHerc0172/volumes/20241024131839-7.910um-53keV-masked.zarr/0/",
    "PHerc1667": "PHerc1667/volumes/20251217075048-2.399um-0.2m-78keV-masked.zarr/2/",
}
META_LIMIT = 16384


def check(ok, message):
    if not ok:
        raise ValueError(message)


def metadata(sc, raw):
    m = json.loads(raw)
    check(m["zarr_format"] == 2 and m["shape"] == list(SHAPE[sc])
          and m["chunks"] == [128]*3 and m["dtype"] == "|u1" and m["order"] == "C"
          and m["compressor"] is None and m["filters"] in (None, [])
          and m["dimension_separator"] == "/" and m["fill_value"] == 0,
          f"Incompatible array: {sc}")


def objects(extra, request):
    """Construct canonical keys and local paths independently of the hashes."""
    check(CHUNK == 128 and URL == f"https://{BUCKET}.s3.us-east-1.amazonaws.com/"
          and request["levels"] == {"PHerc0172": 0, "PHerc1667": 2}
          and request["bytes_per_block"] == BLOCK, "Unexpected source or level")
    union = {sc: set() for sc in PREFIX}
    for name, case in request["cases"].items():
        sc = name.split("_")[0]
        for code in case["zyx"]:
            check(re.fullmatch(r"[0-9]{1,3}/[0-9]{1,3}/[0-9]{1,3}", code), "Invalid key")
            coord = tuple(map(int, code.split("/")))
            check(code == "/".join(map(str, coord)), "Noncanonical key")
            union[sc].add(coord)
    count = sum(map(len, union.values()))
    check(count == request["distinct_blocks"] and count*BLOCK + len(PREFIX)*META_LIMIT <= CAP,
          "Unexpected request count or budget")
    for sc, prefix in PREFIX.items():
        check(prefix == SCANS[sc]["ct"] + str(LEVEL[sc]) + "/"
              and LEVEL[sc] == request["levels"][sc], "CT registration changed")
        yield sc, None, prefix + ".zarray", extra / "ct" / sc / str(LEVEL[sc]) / ".zarray"
        for coord, (key, dest, size) in zip(sorted(union[sc]), jobs(extra, sc, union[sc]), strict=True):
            check(size == BLOCK and key == prefix + "/".join(map(str, coord)), "Wrong scan key")
            yield sc, coord, key, dest


class Reader:
    """Only the two official levels. Never interpret a transport error as air."""

    def __init__(self):
        self.opener = urllib.request.build_opener(DirectOnly())
        self.reserved = 0

    def get(self, suffix, limit):
        for attempt in range(3):
            self.reserved += limit
            check(self.reserved <= CAP, "Download budget exhausted")
            try:
                with self.opener.open(URL + suffix, timeout=45) as f:
                    check(f.status == 200 and f.geturl() == URL + suffix, "Unexpected response")
                    size = f.headers.get("Content-Length")
                    if size is not None:
                        check(0 < int(size) <= limit, "Invalid content length")
                    if limit == BLOCK:
                        check(size is not None and int(size) == BLOCK, "Wrong raw chunk size")
                    raw = f.read(limit + 1)
                    check(0 < len(raw) <= limit and (size is None or int(size) == len(raw)),
                          "Incomplete or oversized response")
                    return raw
            except urllib.error.HTTPError as exc:
                if exc.code not in (408, 429, 500, 502, 503, 504) or attempt == 2:
                    raise
            except (OSError, http.client.IncompleteRead):
                if attempt == 2:
                    raise

    def read(self, sc, key, coord):
        prefix = PREFIX[sc]
        if coord is None:
            check(key == prefix + ".zarray", "Unexpected array request")
            raw = self.get(key, META_LIMIT)
            metadata(sc, raw)
            return raw, False
        check(key == prefix + "/".join(map(str, coord)) and len(coord) == 3
              and all(type(i) is int and 0 <= i*CHUNK < n for i, n in zip(coord, SHAPE[sc])),
              "Unexpected object request")
        try:
            return self.get(key, BLOCK), False
        except urllib.error.HTTPError as exc:
            if exc.code != 404:
                raise
        # The descriptor for this level has already been verified, including fill_value.
        listing = self.get("?list-type=2&max-keys=64&prefix=" + key, 65536)
        root = ElementTree.fromstring(listing)
        keys = [node.text for node in root.findall(".//{*}Key")]
        check(root.findtext("{*}Name") == BUCKET and root.findtext("{*}Prefix") == key
              and root.findtext("{*}IsTruncated") == "false"
              and root.findtext("{*}KeyCount") == str(len(keys))
              and all(k.startswith(key) and k != key for k in keys),
              "Unconfirmed sparse block: " + key)
        return bytes(BLOCK), True


def safe_path(root, path):
    check(root in path.parents and path.resolve() == path and not path.is_symlink(),
          "Unsafe cache path: " + str(path))


def store(root, path, raw):
    """Publish only a complete, verified file; a concurrent writer wins."""
    safe_path(root, path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent) as part:
        part.write(raw)
        part.flush()
        os.link(part.name, path)


def charts(windows, original, followup):
    """Read only the pinned triplets actually used by the 34 placements."""
    sources = [(original, SCANS, json.loads((REPAIR / "sha256.json").read_text())),
               (followup, SELECTED, json.loads((ROOT / "mesh-sha256.json").read_text()))]
    inputs = SimpleNamespace(mesh={s: {} for s in PREFIX}, scale={}, ct={s: {} for s in PREFIX},
                             sparse={s: set() for s in PREFIX})
    turns = {(w.scroll, t) for w in windows for t in (w.turn-1, w.turn, w.turn+1)}
    for sc, t in sorted(turns):
        (cache, spec, pins), = [s for s in sources if str(t) in s[1][sc]["meshes"]]
        check(spec[sc]["volume"] == SCANS[sc]["volume"], "Wrong chart registration")
        prefix = spec[sc]["meshes"][str(t)]
        path = folder(cache, sc, t)
        for name in NAMES:
            f = path / name
            safe_path(cache, f)
            check(f.is_file() and digest(f) == pins[prefix + name], f"Bad chart input: {f}")
        scale = json.loads((path / "meta.json").read_text())["scale"]
        inputs.scale.setdefault(sc, scale[0])
        check(scale == [inputs.scale[sc]]*2, "Mismatched chart spacing")
        inputs.mesh[sc][t] = path
    return inputs


def scan(inputs, original, extra, request, pins, fetch):
    """Populate the small independent array cache on request. Never write to a source."""
    todo = list(objects(extra, request))
    hashes, sparse = pins["sha256"], set(pins["sparse"])
    keys = {key for _, _, key, _ in todo}
    check(len(todo) == len(keys) and keys == set(hashes), "Unexpected CT manifest")
    old = json.loads((REPAIR / "sha256.json").read_text())
    cached = request["cached"]
    check(cached.keys() <= keys and (request["distinct_blocks"]-len(cached))*BLOCK
          == request["additional_bytes"], "Changed CT budget")
    for key, item in cached.items():
        check(item["source"] == "original" and item["sha256"] == old[key] == hashes[key],
              "Conflicting original CT digest")
    zero = sha256(bytes(BLOCK)).hexdigest()
    check(sparse <= keys and all(hashes[key] == zero for key in sparse), "Bad sparse manifest")
    reader = Reader() if fetch else None
    for sc, coord, key, dest in todo:
        safe_path(extra, dest)
        if not dest.exists():
            if not reader:
                raise FileNotFoundError(f"Incomplete CT cache: {key}. Use --fetch to populate it.")
            src = original / dest.relative_to(extra)
            if key in cached and src.exists():
                safe_path(original, src)
                check(src.is_file() and src.stat().st_size == BLOCK, "Bad source CT size")
                raw = src.read_bytes()
            else:
                raw, absent = reader.read(sc, key, coord)
                check(absent == (key in sparse), "Changed sparse status: " + key)
            check(sha256(raw).hexdigest() == hashes[key], "Downloaded or cached CT changed: " + key)
            store(extra, dest, raw)
        check(dest.is_file() and (0 < dest.stat().st_size <= META_LIMIT if coord is None
                                  else dest.stat().st_size == BLOCK)
              and digest(dest) == hashes[key], "Incorrect cache object: " + key)
        if coord is None:
            metadata(sc, dest.read_bytes())
        else:
            inputs.ct[sc][coord] = (dest, hashes[key])
            if key in sparse:
                inputs.sparse[sc].add(coord)
