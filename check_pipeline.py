"""Exercise the combined path, including a forced hold and the actual Zarr bytes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import zlib

import numpy as np

from inspect_gap import changed_blocks, process
from demo import demo
from download import folder
from priority import inspect

CACHE = Path("repair/cache")


class PipelineTest(unittest.TestCase):
    def test_bit_precedence(self):
        import struct
        with TemporaryDirectory() as folder_name:
            paths = [Path(folder_name)/s for s in ["before", "after"]]
            for i, flags in enumerate(([0,1,2,3,0,2,1], [0,1,2,2,3,1,0])):
                paths[i].write_bytes(struct.pack("<iii", 1, 2, 3) + bytes(flags) + bytes(32768-len(flags)))
            [(key, bits)] = list(changed_blocks(*paths))
            self.assertEqual(key, (1, 2, 3))
            self.assertEqual(bits[:7].tolist(), [0,3,12,9,2,6,1])

    def test_real_repair_and_veto(self):
        with TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            example = demo(CACHE, tmp/"example")
            target = tmp/"example/masked.tifxyz"
            sources = [target, *(folder(CACHE, "PHerc0139", t) for t in (35, 37, 47, 49))]
            def before_after():
                return {f: sha256(f.read_bytes()).digest() for p in sources for f in p.iterdir() if f.is_file()}
            original_sources = before_after()
            def run(first, out):
                return process(target, folder(CACHE, "PHerc0139", first),
                               folder(CACHE, "PHerc0139", first+2), example["box_rc_hw"],
                               example["shape_zyx"], 9.362, out)
            out = tmp/"accepted-for-review"
            r = run(35, out)
            self.assertEqual(r["status"], "REVIEW")
            self.assertEqual(r["priority"]["status"], "REVIEW")
            self.assertTrue((out/"review.tifxyz/meta.json").is_file())
            self.assertEqual(json.loads((out/"review.json").read_text())["coverage"]["bits"],
                             r["coverage"]["bits"])
            zroot = out/"changes.zarr"
            meta = json.loads((zroot/"0/.zarray").read_text())
            self.assertEqual(meta["shape"], r["shape_zyx"])
            self.assertEqual(meta["chunks"], [32]*3)
            self.assertEqual(meta["fill_value"], 0)
            axes = json.loads((zroot/".zattrs").read_text())["multiscales"][0]
            self.assertEqual([a["name"] for a in axes["axes"]], list("zyx"))
            self.assertEqual(axes["datasets"][0]["coordinateTransformations"][0]["scale"], [9.362]*3)
            try:
                import zarr
            except ImportError:
                zarr = None
            if zarr is not None:
                actual = zarr.open_array(str(zroot/"0"), mode="r")
                self.assertEqual(list(actual.shape), r["shape_zyx"])
                self.assertEqual(actual.dtype, np.uint8)
                self.assertEqual(actual[0, 0, 0], 0)
            counts = np.zeros(16, np.int64)
            blocks_read = 0
            for chunk in (zroot/"0").glob("[0-9]*"):
                arr = np.frombuffer(zlib.decompress(chunk.read_bytes()), np.uint8)
                self.assertEqual(arr.size, 32**3)
                counts += np.bincount(arr, minlength=16)
                if zarr is not None:
                    key = tuple(map(int, chunk.name.split(".")))
                    np.testing.assert_array_equal(actual.blocks[key], arr.reshape((32,)*3))
                blocks_read += 1
            if zarr is not None:
                print("Zarr", zarr.__version__, "read and verified", blocks_read, "stored chunks.")
            counts[0] = 0
            expected = {str(i): int(n) for i, n in enumerate(counts) if n}
            self.assertEqual(expected, r["coverage"]["nonzero_counts"])
            self.assertGreater(counts[2], 0)
            self.assertGreater(counts[3], 0)
            print("Development example:", r["sites"], "changed grid sites; bit counts", expected)
            with self.assertRaises(ValueError):
                run(35, out)
            with self.assertRaises(ValueError):
                run(35, target/"nested")
            held = tmp/"held"
            self.assertEqual(run(47, held)["status"], "HOLD")
            self.assertEqual([p.name for p in held.iterdir()], ["review.json"])
            denied = json.loads((held/"review.json").read_text())
            self.assertEqual(inspect({}, denied)["status"], "HOLD")
            self.assertEqual(inspect({}, {**r, "cross_any": 1})["status"], "UNRANKED")
            self.assertEqual(inspect({}, {**r, "panel": True})["status"], "UNRANKED")
            self.assertEqual(original_sources, before_after())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    CACHE = parser.parse_args().cache.resolve()
    unittest.main(argv=["check_pipeline.py"], verbosity=2)
