"""Offline regression tests for the local CT reader, review gates and export.

Run from the project root after building coverage. No scroll download required.
"""
import hashlib
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import tifffile

from inspect_gap import process
from crossings import GuideFaces, count_crossings, internal_crossings
from evidence.numerics import corners, pierce
from local_ct import LocalScan
from mesh import write
from profile_flow import locked
from repair import run
from review_stack import candidate, local
from selection import edge_panel


def save(path, data):
    path.write_text(json.dumps(data, allow_nan=False))


def chart():
    row, col = np.mgrid[:15, :15]
    grid = np.stack([16+4*col, 17+4*row, np.full_like(row, 64)], axis=-1)
    mask = np.zeros(grid.shape[:2], bool)
    mask[4:11, 4:11] = True
    return grid.astype("f4"), mask


def surface(x, y, sign):
    return 64 + sign * 2 * np.exp(-((x-44.)**2 + (y-45.)**2)/120.)


def signal(x, y, z, sign=1):
    return 15+200*np.exp(-.5*((z-surface(x, y, sign))/1.15)**2)


def header(path, shape, chunks, codec=None):
    path.mkdir(parents=True)
    save(path/".zarray", dict(zarr_format=2, dtype="|u1", order="C", shape=shape,
                              chunks=chunks, compressor=codec, fill_value=0, filters=None))


class ScanTests(unittest.TestCase):
    def test_direction_bound_and_anchors(self):
        x, mask = chart()
        for sign, factor in product((-1, 1), (1, 2, 4)):
            ref = surface(x[..., 0], x[..., 1], sign)
            scaled = x*factor
            result, log = locked(scaled, mask, lambda p: signal(*np.moveaxis(p, -1, 0), sign), factor)
            self.assertEqual(log["status"], "proposed")
            self.assertLessEqual(log["actual_max_voxels"], 2.51)
            self.assertGreater(sign*(result[7, 7, 2]/factor-64), .8)
            self.assertLess(abs(result[..., 2]/factor - ref)[mask].mean(), .65*abs(64-ref)[mask].mean())
            np.testing.assert_array_equal(scaled[~mask].view("u4"), result[~mask].view("u4"))
            np.testing.assert_array_equal(result[..., :2], scaled[..., :2])

    def test_flat_and_invalid_signal(self):
        x, mask = chart()
        x[0, 0, 0] = -0.
        for value in (0, 98, 255):
            result, log = locked(x, mask, lambda q: np.full(q.shape[:2], value), 1)
            self.assertEqual(log["status"], "no signal")
            np.testing.assert_array_equal(result.view("u4"), x.view("u4"))
        for invalid in (np.nan, -1., 256.):
            with self.assertRaises(ValueError):
                locked(x, mask, lambda q: np.full(q.shape[:2], invalid), 1)

    def test_compressed_blocks(self):
        import numcodecs
        data = np.arange(16**3, dtype=np.uint8).reshape((16,)*3)
        for i, codec in enumerate((numcodecs.Blosc(), numcodecs.Zstd(),
                                   numcodecs.Zlib(), numcodecs.GZip())):
            with self.subTest(codec=codec), TemporaryDirectory() as tmp:
                root = Path(tmp)/str(i)
                header(root, data.shape, data.shape, codec.get_config())
                p = root/"0.0.0"
                p.write_bytes(codec.encode(data.tobytes()))
                reader = LocalScan(root, data.shape)
                np.testing.assert_array_equal(reader.read((0, 0, 0)), data)
                p.write_bytes(b"corrupt")
                with self.assertRaises(ValueError):
                    reader.read((0, 0, 0))

    def test_trilinear_corners_and_missing_blocks(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)/"array"
            header(root, [64]*3, [16]*3)
            r = LocalScan(root, [64]*3)
            point = np.array([[[15.5, 15.5, 15.5]]])
            for k in product((0, 1), repeat=3):
                (root/".".join(map(str, k))).write_bytes(bytes([100*k[0]+10*k[1]+k[2]])*16**3)
            r.prepare(point)
            self.assertEqual(r.sample(point).item(), 55.5)
            self.assertEqual(r.sample(np.array([[[16., 15., 15.]]])).item(), 1.)
            r.loaded[1, 1, 1] = False
            with self.assertRaisesRegex(ValueError, "interpolation"):
                r.sample(point)
            zero = root/"0.0.0"
            zero.write_bytes(bytes(16**3-1))
            with self.assertRaisesRegex(ValueError, "Truncated"):
                r.prepare(point)
            zero.unlink()
            with self.assertRaisesRegex(ValueError, "unavailable"):
                r.prepare(point)
            with self.assertRaisesRegex(ValueError, "unavailable"):
                r.region((slice(15, 17),)*3)

    def test_axis_scale_and_offset(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"2"
            header(path, [32]*3, [16]*3)
            attrs = path.parent/".zattrs"
            def frame(order="zyx", units=None, pitch=4, extra=False):
                axes = [{"name": d, "type": "space"} for d in order]
                if units:
                    for d in axes:
                        d["unit"] = units
                transforms = [{"type": "scale", "scale": [pitch]*3}]
                if extra:
                    transforms.append({"type": "translation", "translation": [1, 0, 0]})
                save(attrs, {"multiscales": [{"axes": axes, "datasets": [
                    {"path": "2", "coordinateTransformations": transforms}]}]})
                return LocalScan(path, [32]*3, factor=4, pitch=2.399)
            self.assertEqual(frame().frame, "relative to native voxels")
            self.assertEqual(frame(units="micrometer", pitch=9.596).frame, "micrometer")
            for kw in (dict(order="xyz"), dict(units="meter"), dict(extra=True), dict(pitch=1)):
                with self.assertRaises(ValueError):
                    frame(**kw)
            with self.assertRaises(ValueError):
                LocalScan(path, [32, 32, 30])
            save(path/".zattrs", {"_ARRAY_DIMENSIONS": ["x", "y", "z"]})
            with self.assertRaisesRegex(ValueError, "axes"):
                frame()


class ExportTests(unittest.TestCase):
    shape = (128, 256, 256)
    box = (0, 0, 15, 15)

    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.base, self.mask = chart()
        self.inputs = []
        for z in (64, 60, 68, 80, 84):
            path = self.root/f"plane{z}"
            grid = self.base.copy()
            grid[..., 2] = z
            write(path, grid, [.25]*2)
            self.inputs.append(path)
        self.ct = self.root/"ct"
        header(self.ct, self.shape, [64, 128, 128])
        self.dest = self.root/"review"

    def populate(self):
        for i, j, k in product((0, 1), repeat=3):
            z, y, x = np.ogrid[i*64:i*64+64, j*128:j*128+128, k*128:k*128+128]
            (self.ct/f"{i}.{j}.{k}").write_bytes(signal(x, y, z).round().astype("u1").tobytes())

    def fit(self, **kw):
        return process(*self.inputs[:3], self.box, self.shape, 2., self.dest, refit=True, **kw)

    def test_refit_against_manual_opening(self):
        self.populate()
        def digests():
            return {p: hashlib.sha256(p.read_bytes()).digest() for folder in self.inputs
                    for p in folder.iterdir()}
        before = digests()
        a = self.fit(ct=self.ct)
        masked = self.base.copy()
        masked[self.mask] = -1.
        path = self.root/"manual"
        write(path, masked, [.25]*2)
        b = process(path, *self.inputs[1:3], self.box, self.shape, 2., self.root/"second", ct=self.ct)
        self.assertEqual(before, digests())
        self.assertEqual(a["status"], "REVIEW")
        self.assertEqual(a["priority"]["status"], "UNRANKED")
        self.assertEqual(a["output_xyz_sha256"], b["output_xyz_sha256"])
        self.assertNotEqual(a["coverage"]["nonzero_counts"], b["coverage"]["nonzero_counts"])
        self.assertEqual(candidate(self.dest)[0]["sites"], 49)
        with self.assertRaisesRegex(ValueError, "fully measured"):
            run(path, *self.inputs[1:3], self.box, self.shape, refit=True)

    def test_both_vetoes_prevent_output(self):
        # An unavailable CT cannot turn an early geometry veto into a read failure.
        result = process(self.inputs[0], *self.inputs[3:5], self.box, self.shape, 2.,
                         self.dest, refit=True, ct=self.ct)
        self.assertEqual(result["status"], "HOLD")
        self.assertEqual(result["ct"]["status"], "not run: geometry held")
        self.assertEqual(list(self.dest.iterdir()), [self.dest/"review.json"])
        self.dest = self.root/"held-after-ct"
        def distorted(x, mask):
            x[7, 7, 0] += 2.5
            return x, {"status": "synthetic distortion"}
        with patch("local_ct.refinement", return_value=distorted):
            result = self.fit(ct=self.ct)
        self.assertEqual(result["status"], "HOLD")
        self.assertFalse(result["before_ct"]["hold"])
        self.assertIn("distortion", result["hold"])
        self.assertEqual(list(self.dest.iterdir()), [self.dest/"review.json"])

    def test_changed_anchor_and_absent_ct(self):
        def altered(x, mask):
            x[0, 0, 0] += 1
            return x, {}
        with self.assertRaisesRegex(ValueError, "anchor"):
            run(*self.inputs[:3], self.box, self.shape, self.dest, refit=True, adjust=altered)
        with self.assertRaisesRegex(ValueError, "unavailable"):
            self.fit(ct=self.ct)
        self.assertFalse(self.dest.exists())

    def test_zero_blocks_are_valid_but_cannot_support_a_ct_export(self):
        for i in (0, 1):
            (self.ct/f"{i}.0.0").write_bytes(bytes(64*128*128))
        report = self.fit(ct=self.ct)
        self.assertEqual(report["ct"]["status"], "no signal")
        self.assertEqual(report["ct"]["actual_mean_voxels"], 0.)
        self.assertEqual(report["status"], "HOLD")
        self.assertEqual(list(self.dest.iterdir()), [self.dest/"review.json"])

    def test_four_edges_and_remote_target(self):
        x = self.base[:12].copy()
        x[4:] = -1.
        for d, a in (("down", x), ("up", x[::-1]), ("right", x.transpose(1, 0, 2)),
                     ("left", x[::-1].transpose(1, 0, 2))):
            np.testing.assert_array_equal(edge_panel(a, (0, 0, *a.shape[:2]), d), x)
        # A measured wall far away in UV pierces this otherwise flat proposal.
        target = np.full((12, 27, 3), -1., dtype="f4")
        target[:, :15] = x
        yy, zz = np.mgrid[:12, :5]
        target[:, 22:] = np.stack([np.full(yy.shape, 30.25), 20+4*yy, 55+4*zz], axis=-1)
        source = self.root/"full"
        write(source, target, [.25]*2)
        r = process(source, *self.inputs[1:3], (0, 0, 12, 15), self.shape, 2., self.dest, edge="down")
        self.assertEqual(r["cross_any"], 0)
        self.assertGreater(r["target_intersections"]["cross_any"], 0)
        self.assertIn("measured target", r["hold"])
        self.assertFalse(r["written"])

    def test_crossings_inside_the_new_patch(self):
        # Make two touched quads separated in UV by an unselected cell.
        # Horizontal square and an offset vertical wall cross in 3D.
        a = np.array([[[2, 2, 4], [6, 2, 4]], [[2, 6, 4], [6, 6, 4]]], dtype="f4")
        b = np.array([[[3, 1, 3], [3, 7, 3]], [[3, 1, 7], [3, 7, 7]]], dtype="f4")
        mask = np.zeros((2, 4), bool)
        mask[:, [0, 3]] = True
        for x, y in ((a, b), (b, a)):
            self.assertEqual(internal_crossings(np.hstack((x, y)), mask, 4.), 2)
            self.assertEqual(count_crossings(x, mask[:, :2], [GuideFaces(y, 4.)])["cross_any"], 1)
        # Edge contact and coplanar overlap lie outside the strict predicate.
        for y in (a, b+[3, 0, 0], b+[0, 0, 1], b+[0, 0, 4]):
            self.assertEqual(internal_crossings(np.hstack((a, y)), mask, 4.), 0)
        # Two diagonals of the SAME nonplanar cell are never a test pair.
        a[0, 1, 2] += 1
        self.assertEqual(internal_crossings(a, mask[:, :2], 4.), 0)
        # Adjacent cells on a sloping surface meet only at the shared boundary.
        grid = self.base.copy()
        grid[..., 2] += .005*grid[..., 0]*grid[..., 1]
        self.assertEqual(internal_crossings(grid, np.ones(grid.shape[:2], bool), 4.), 0)

    def test_patch_index_against_all_pairs(self):
        # Independent plane-and-area predicate, all pairs, no box pruning.
        rng = np.random.default_rng(2310)
        y, x = np.mgrid[:9, :10]
        clean = np.stack((x, y, .03*x*y), axis=-1)
        counts = []
        for noise in (0., .05, .4, .8, 1.6):
            grid = (100 + 4*clean + 4*noise*rng.normal(size=clean.shape)).astype("f4")
            mask = rng.random(x.shape) > .6
            faces = corners(grid)[corners(mask).any(-1)].astype(float)/4
            i, j = np.triu_indices(len(faces), 1)
            found = np.zeros(len(i), dtype=bool)
            for p, q in product(range(4), repeat=2):
                a, b = np.delete(faces[i], p, axis=1), np.delete(faces[j], q, axis=1)
                found |= pierce(a, b) | pierce(b, a)
            expected = np.union1d(i[found], j[found]).size
            counts.append(expected)
            self.assertEqual(internal_crossings(grid, mask, 4.), expected)
        self.assertEqual(counts[0], 0)
        self.assertGreater(max(counts), 0)

    def test_internal_veto_at_either_stage(self):
        for name, counts in (("geometry", [2]), ("adjusted", [0, 2])):
            self.dest = self.root/name
            if name == "adjusted":
                self.populate()
            with patch("repair.internal_crossings", side_effect=counts):
                result = self.fit(ct=self.ct)
            self.assertEqual(result["status"], "HOLD")
            self.assertEqual(result["patch_cross_any"], 2)
            self.assertIn("within the proposed patch", result["hold"])
            self.assertEqual(list(self.dest.iterdir()), [self.dest/"review.json"])
            if name == "geometry":
                self.assertEqual(result["ct"]["status"], "not run: geometry held")
            else:
                self.assertEqual(result["before_ct"]["patch_cross_any"], 0)

    def test_reject_stale_record_chart_ct_and_map(self):
        self.populate()
        self.fit(ct=self.ct)
        center = (44, 45, 64)
        local(self.dest, self.ct, center, self.root/"clean.html")
        def reject():
            with self.assertRaises(ValueError):
                local(self.dest, self.ct, center, self.root/"invalid.html")
            self.assertFalse((self.root/"invalid.html").exists())
        report = self.dest/"review.json"
        raw = report.read_bytes()
        record = json.loads(raw)
        record["coverage"]["nonzero_counts"] = {}
        save(report, record)
        reject()
        report.write_bytes(raw)
        coord = self.dest/"review.tifxyz/x.tif"
        raw = coord.read_bytes()
        grid = tifffile.imread(coord)
        grid[7, 7] += 1
        tifffile.imwrite(coord, grid, metadata=None)
        reject()
        coord.write_bytes(raw)
        part = self.ct/"1.0.0"
        raw = part.read_bytes()
        part.write_bytes(bytes(len(raw)))
        reject()
        part.write_bytes(raw)
        next((self.dest/"changes.zarr/0").glob("[0-9]*")).unlink()
        reject()


if __name__ == "__main__":
    unittest.main(verbosity=2)
