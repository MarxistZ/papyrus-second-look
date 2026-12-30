"""Small offline checks, plus an optional two-frame test of the real executable."""
import argparse
from hashlib import sha256
from io import BytesIO, StringIO
from pathlib import Path
import struct
from types import SimpleNamespace
import unittest

import numpy as np

from compare import HERE, LARGE, MASKED_SHA256, ROOT, SCANS, join_audit, measure, packet, read_csv, release
from download import folder
from mesh import read
from report import checked
from sampling import Case, shape


def plane(h, w):
    y, x = np.mgrid[:h, :w]
    return np.dstack((x*20+1, y*20+10, y*0+5)).astype("<f4")


def synthetic(border):
    truth = plane(11, 13)
    source = truth.copy()
    source[3:8, 4:9] = -1
    if border:
        source[0, 0] = truth[0, 0] = -1
    return source, truth


def smoke_input():
    frames = []
    for border in (False, True):
        array, _ = synthetic(border)
        frames.append(struct.pack("<II", *array.shape[:2]) + array.tobytes())
    return b"".join(frames)


def check_smoke(path):
    f = BytesIO(path.read_bytes())
    for border in (False, True):
        source, expected = synthetic(border)
        if struct.unpack("<i", f.read(4)) != (25,):
            raise ValueError("Expected the 25 interior sites only")
        observed = np.frombuffer(f.read(source.nbytes), "<f4").reshape(source.shape)
        anchor = source[..., 0] >= 0
        np.testing.assert_array_equal(observed[anchor].view("<u4"), source[anchor].view("<u4"))
        np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-5)
    if f.read(1):
        raise ValueError("Trailing data")
    print("Both flat holes recovered; the border sentinel remained untouched.")


def check_streams(cache, table, streams):
    """Start from CSV origins on the full-resolution mesh, bypassing sample() and scores()."""
    source, filled = (BytesIO(p.read_bytes()) for p in streams)
    rows = read_csv(table)
    holdout = release()
    checked(rows, holdout)
    actual = {r["case"]: r for r in rows}
    previous = None
    for name, records in holdout.items():
        r = records[0]
        if r["kind"] not in LARGE:
            continue
        observed = actual[name]
        scroll, turn = r["scroll"], int(r["turn"])
        if (scroll, turn) != previous:
            grid, _ = read(folder(cache, scroll, turn))
            previous = scroll, turn
        s, y, x = (int(r[k]) for k in ("stride", "row", "col"))
        m = shape(r["kind"])
        h, w = m.shape
        ref = grid[s*y:s*(y+h):s, s*x:s*(x+w):s]
        blind = ref.copy()
        blind[m] = -1
        a, b = source.read(8 + ref.nbytes), filled.read(4 + ref.nbytes)
        if (a != struct.pack("<II", h, w) + blind.tobytes() or b[:4] != struct.pack("<i", int(m.sum()))
                or sha256(a).hexdigest() != observed["input_sha256"]
                or sha256(b).hexdigest() != observed["output_sha256"]):
            raise ValueError(f"Stream mismatch: {name}")
        p = np.frombuffer(b, "<f4", offset=4).reshape(ref.shape)
        np.testing.assert_array_equal(p[~m].view("<u4"), ref[~m].view("<u4"))
        v, u = np.nonzero(m)
        xyz = ref.astype(float)
        n = np.cross(xyz[v+1, u] - xyz[v-1, u], xyz[v, u+1] - xyz[v, u-1])
        n /= np.maximum(np.linalg.norm(n, axis=1)[:, None], 4e-10)
        delta = (p[m] - xyz[m]) * SCANS[scroll]["pitch_um"]
        normal = abs((delta*n).sum(axis=1))
        error = np.linalg.norm(delta, axis=1)
        values = {"mean_normal_um": normal.mean(), "p95_normal_um": np.percentile(normal, 95),
                  "max_normal_um": normal.max(), "mean_xyz_um": error.mean(), "mse_xyz_um2": (error**2).mean(),
                  **{f"over{k}": (normal > k).sum() for k in (50, 100, 150)}}
        for k, score in values.items():
            if not np.isclose(score, float(observed[k]), rtol=0, atol=1e-7):
                raise ValueError(f"Independent calculation differs: {name} {k}")
    if source.read(1) or filled.read(1):
        raise ValueError("Trailing stream bytes")
    print("540 source windows, frame hashes, anchors and independently calculated errors agree.")


class Checks(unittest.TestCase):
    def setUp(self):
        m = shape("square")
        self.case = Case("PHerc0139", 26, 0, "square", 0, 0, 1, 20., plane(*m.shape), m)

    def test_hidden_coordinates_never_enter_frame(self):
        c = self.case
        before = packet(c)
        c.xyz[c.missing] += (50, 500, 5000)
        self.assertEqual(before, packet(c))
        a = np.frombuffer(before, "<f4", offset=8).reshape(c.xyz.shape)
        self.assertTrue((a[c.missing] == -1).all())
        np.testing.assert_array_equal(a[~c.missing], c.xyz[~c.missing])

    def test_failures_are_visible(self):
        c = self.case
        c.xyz[0, 0, 0] = 0.
        frame = packet(c)
        def check(x, count=529):
            return measure(c, frame, struct.pack("<i", count) + x.tobytes())[0]
        self.assertEqual(check(c.xyz)["mean_normal_um"], 0.)
        self.assertEqual(check(c.xyz, 528)["status"], "fill_count")
        changed = c.xyz.copy()
        changed[0, 0, 0] = -0.
        self.assertEqual(check(changed)["status"], "changed_anchor")
        self.assertEqual(check(c.source)["invalid_fill"], 529)
        self.assertIn("exception", check(c.source, -1)["status"])
        with self.assertRaises(ValueError):
            measure(c, frame, frame[:42])

    def test_diagnostic_stream_binding(self):
        def stream(text):
            return SimpleNamespace(open=lambda **_: StringIO(text))
        row = {"case": "synthetic", "n": 529}
        header = f"MATCH,{MASKED_SHA256},test\n"
        line = "CERES,2000,SPARSE_NORMAL_CHOLESKY,SUITE_SPARSE,1587,NO_CONVERGENCE,1,2000,2,1\n"
        join_audit([row], stream(header+line), "test")
        self.assertEqual(row["termination"], "NO_CONVERGENCE")
        for bad in (header, header+line*2, header+line.replace("1587", "1023"), header.replace("test", "other")+line):
            with self.assertRaises(ValueError):
                join_audit([row], stream(bad), "test")

    def test_smoke_digest(self):
        self.assertEqual(sha256(smoke_input()).hexdigest(),
                         "c142a20e51741c24258191895f40ae0377223b595e9c8b0b51149eaf426c0021")

    def test_release_pairing(self):
        rows = read_csv(HERE / "results/cases.csv")
        original = release()
        checked(rows, original)
        for bad in (rows[1:], [rows[1], *rows[1:]], [{**rows[0], "col": "-1"}, *rows[1:]]):
            with self.assertRaises(ValueError):
                checked(bad, original)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--smoke-input", type=Path)
    p.add_argument("--smoke-output", type=Path)
    p.add_argument("--streams", type=Path, nargs=2, metavar=("MASKED", "PREDICTIONS"))
    p.add_argument("--cache", type=Path, default=ROOT / "cache")
    p.add_argument("--table", type=Path, default=HERE / "results/cases.csv")
    args = p.parse_args()
    if args.smoke_input:
        with args.smoke_input.open("xb") as f:
            f.write(smoke_input())
    if args.smoke_output:
        check_smoke(args.smoke_output)
    if args.streams:
        check_streams(args.cache, args.table, args.streams)
    if not (args.smoke_input or args.smoke_output or args.streams):
        unittest.main(argv=["tests.py"])
