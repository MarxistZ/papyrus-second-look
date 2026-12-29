"""Regression checks on public PHerc0139 meshes. Use the development cache only."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import tifffile

from baselines import energy, vc_objective
from ct import SHAPE
from crossings import GuideFaces, count_crossings
from demo import demo
from download import ROOT, folder
from mesh import read, write
from repair import parse_region, run
from regions import cases
from sampling import load_triplet, sample
from solver import estimate, patch_start, system


CACHE = Path("cache")
SCROLL = "PHerc0139"


class RealDataChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.target, cls.step, cls.guides = load_triplet(CACHE, SCROLL, 36)
        cls.cases = list(sample(cls.target, cls.step, SCROLL, 36, 5))
        cls.chart = cls.cases[0]
        cls.a, cls.b = (folder(CACHE, SCROLL, k) for k in (35, 37))

    def test_protocol_digests(self):
        for record in (ROOT / "protocol.sha256").read_text().splitlines():
            digest, name = record.split()
            self.assertEqual(digest, hashlib.sha256((ROOT / name).read_bytes()).hexdigest())

    def test_no_peeking_and_guide_order(self):
        for c in self.cases:
            with self.subTest(kind=c.kind):
                m = c.missing
                source = c.source
                poisoned = c.xyz.copy()
                poisoned[m] = np.nan
                x = estimate(source, m, self.step, self.guides)[0]["guided"]
                y = estimate(poisoned, m, self.step, self.guides[::-1])[0]["guided"]
                z = estimate(c.xyz, m, self.step, self.guides)[0]["guided"]
                np.testing.assert_array_equal(x, y)
                np.testing.assert_array_equal(x, z)
                np.testing.assert_array_equal(x[~m].view("u4"), c.xyz[~m].view("u4"))

    def test_clamped_stationarity(self):
        for c in self.cases:
            sys = system(c.missing)
            a = patch_start(c.source, c.missing, self.step)
            residual = (sys.bend @ a.reshape(-1, 3))[c.missing.ravel()]
            self.assertLess(abs(residual).max(), 2e-10)

    def test_spacing_gradient_and_solver(self):
        c = self.cases[-1]
        m = c.missing
        a = patch_start(c.source, m, self.step)
        a -= a[0, 0]
        x = a[m].ravel()
        d = np.random.default_rng(19).normal(size=x.shape)
        loss, grad = energy(a, m, x)
        eps = 1e-6
        fd = (energy(a, m, x+eps*d)[0] - energy(a, m, x-eps*d)[0]) / (2*eps)
        self.assertAlmostEqual(grad @ d, fd, places=7)
        ref, _, _ = vc_objective(c.source, m, self.step, maxiter=5000)
        np.testing.assert_array_equal(ref[~m], c.xyz[~m])
        self.assertGreater(loss, 0)

    def test_dry_run_then_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            d = demo(CACHE, base)
            self.assertEqual(d["sites"], 529)
            self.assertEqual(d["status"], "REVIEW")
            self.assertLess(abs(d["mean_normal_um"] - 13.18775), .1)
            damaged = base / "masked.tifxyz"
            out = base / "review.tifxyz"
            meta = json.loads((out / "meta.json").read_text())
            self.assertEqual(len(meta["wrapfill"]["changed_rc_in_box"]), 529)
            self.assertEqual(meta["scale"], read(damaged)[1]["scale"])
            record = run(damaged, self.a, self.b, d["box_rc_hw"], SHAPE[SCROLL])
            self.assertFalse(record["written"])
            self.assertEqual(record["status"], "REVIEW")
            with self.assertRaises(ValueError):
                run(damaged, self.a, self.b, d["box_rc_hw"], SHAPE[SCROLL], out)
            with self.assertRaises(ValueError):
                read(out)  # A proposal cannot silently become a new measurement.

    def test_wrong_guides_stop_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            c = self.chart
            src = base / "in"
            write(src, c.source, (1/self.step,)*2)
            box = (0, 0, *c.missing.shape)
            out = base / "out"
            info = run(src, folder(CACHE, SCROLL, 47), folder(CACHE, SCROLL, 49),
                       box, SHAPE[SCROLL], out)
            self.assertEqual(info["status"], "HOLD")
            self.assertFalse(out.exists())
            with self.assertRaises(ValueError):
                run(src, self.a, self.a, box, SHAPE[SCROLL], out)
            with self.assertRaises(ValueError):
                run(src, self.a, self.b, box, (5, 5, 5), out)
            self.assertFalse(out.exists())

    def test_real_intersection_veto(self):
        c, _ = list(cases(CACHE, "natural"))[1]
        paths = [folder(CACHE, SCROLL, w) for w in (47, 49)]
        faces = [GuideFaces(read(path)[0], c.step) for path in paths]
        original = count_crossings(c.xyz, c.missing, faces)
        self.assertEqual(original["cross_any"], 199)
        self.assertLessEqual(original["cross_all"], original["cross_ac"])
        with tempfile.TemporaryDirectory() as tmp:
            src, out = Path(tmp) / "source", Path(tmp) / "review"
            write(src, c.source, (1/c.step,)*2)
            record = run(src, paths[0], paths[1], (0, 0, *c.missing.shape), SHAPE[SCROLL], out)
            self.assertEqual(record["status"], "HOLD")
            self.assertEqual(record["hold"], "triangle intersects a guide")
            self.assertGreater(record["cross_any"], 0)
            self.assertFalse(out.exists())

    def test_masks_and_frame(self):
        c = self.chart
        with self.assertRaises(ValueError):
            parse_region(c.xyz, (0, 0, *c.missing.shape), False)
        with self.assertRaises(ValueError):
            parse_region(c.source, (1, 1, 27, 27), False)
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "chart"
            write(src, c.source, (1/self.step,)*2)
            tifffile.imwrite(src / "mask.tif", (~c.missing).astype(np.uint8)*255)
            with self.assertRaises(ValueError):
                read(src)

    def test_windows_disjoint(self):
        for t in (36, 48):
            target, meta = read(folder(CACHE, SCROLL, t))
            used = np.zeros(target.shape[:2], bool)
            for c in sample(target, 1/meta["scale"][0], SCROLL, t, 60):
                h, w = c.missing.shape
                area = np.s_[c.row:c.row+h, c.col:c.col+w]
                self.assertFalse(used[area].any())
                used[area] = True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    arg = parser.parse_args()
    CACHE = arg.cache
    unittest.main(argv=["tests.py"], verbosity=2)
