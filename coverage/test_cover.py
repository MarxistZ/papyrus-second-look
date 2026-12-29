"""Offline tests for the geometric and serialization contracts."""
from array import array
from fractions import Fraction as Q
import json
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory
import unittest
import zlib

from PIL import Image

from check_witness import check, point, quantize
from voxelize import HERE, blocks, export, load, run

CHECKED = "--checked" in sys.argv


def grid(width, height, fn):
    pts = [fn(x,y) for y in range(height) for x in range(width)]
    return width,height,[array("f", a) for a in zip(*pts)]


def unpack(path):
    sets = [set(),set(),set()]
    for (bx,by,bz), data in blocks(path):
        for i, flags in enumerate(data):
            if not flags:
                continue
            p = (32*bx + i%32, 32*by + i//32%32, 32*bz + i//1024)
            for j in range(3):
                if flags & (1 << j):
                    sets[j].add(p)
    sets[1] -= sets[0]
    return sets


def diagonal_count(points):
    return sum((x+d,y+1,z) in points and (x+d,y,z) not in points and
               (x,y+1,z) not in points for x,y,z in points for d in [-1,1])


class CoverageTest(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory(dir=HERE / ".build")
        self.addCleanup(work.cleanup)
        self.path = Path(work.name)

    def test_output(self):
        mesh = grid(3,3,lambda x,y: (30+2*x, 30+2*y, 1.5))
        flags = self.path / "raw"
        result = run(mesh, [5,34,34], rate=4, dump=flags, checked=CHECKED)
        hit, pending, ref = unpack(flags)
        expected = {(x,y,2) for y in range(30,34) for x in range(30,34)}
        self.assertEqual(hit,expected)
        self.assertFalse(pending)
        self.assertEqual(ref,expected)
        folder = self.path / "vol.zarr"
        export(folder,flags,result,9.362)
        meta = json.loads((folder / "0/.zarray").read_text())
        self.assertEqual(meta["shape"], [5,34,34])
        coords=set()
        for path in (folder / "0").glob("[0-9]*"):
            z,y,x = map(int,path.name.split("."))
            for i, v in enumerate(zlib.decompress(path.read_bytes())):
                if v:
                    coords.add((x*32+i%32,y*32+i//32%32,z*32+i//1024))
        self.assertEqual(coords,expected)
        with self.assertRaises(FileExistsError):
            export(folder,flags,result,9.362)

    def test_diagonal_block_corners_and_half_open_planes(self):
        for sign in (1,-1):
            mesh = grid(2,2,lambda x,y: (31+x,31.5+sign*(x-.5),29+y))
            flags = self.path / "raw"
            result = run(mesh,[100]*3,depth=10,rate=4,dump=flags,checked=CHECKED)
            hit,pending,ref = unpack(flags)
            self.assertEqual(result["axial_diagonals_hit"],diagonal_count(hit))
            self.assertEqual(result["axial_diagonals_uniform"],diagonal_count(ref))
            if sign==1:
                self.assertEqual(result["axial_diagonals_hit"],2)
                self.assertFalse(pending)
                self.assertEqual(hit,{(x,x,z) for x in (31,32) for z in (29,30)})
            else:
                # x+y=63 passes through (31.5,31.5); the tie goes up on both axes.
                self.assertEqual(result["axial_diagonals_hit"],0)
                self.assertIn((32,32,30),hit)

    def test_partial_domain_and_invalid_vertices(self):
        mesh = grid(4,4,lambda x,y: (x,y,1) if x!=2 or y!=2 else (float("nan"),y,1))
        result = run(mesh,[10]*3,checked=CHECKED)
        self.assertEqual(result["cells"],5)
        bad = grid(3,3,lambda x,y: (-1,y,1))
        self.assertEqual(run(bad,[10]*3,checked=CHECKED)["hit"],0)
        self.assertEqual(run(mesh,[1,10,10],checked=CHECKED)["hit"],0)
        with self.assertRaisesRegex(RuntimeError,"exact domain"):
            run(grid(3,3,lambda x,y: (x,y,0.123)),[10]*3,checked=CHECKED)
        with self.assertRaisesRegex(RuntimeError,"exact domain"):
            run(grid(2,2,lambda x,y: (x,y,65537)),[10]*3,checked=CHECKED)

    def test_tiff_mask_and_zero_coordinates(self):
        (self.path/"meta.json").write_text('{"format":"tifxyz"}')
        for letter,fn in [("x",lambda x,y:x),("y",lambda x,y:y),("z",lambda x,y:1)]:
            im=Image.new("F",(4,4))
            im.putdata([fn(x,y) for y in range(4) for x in range(4)])
            im.save(self.path / f"{letter}.tif")
        mask=Image.new("L",(8,8),255)
        mask.putpixel((5,5),0)
        mask.save(self.path / "mask.tif")
        self.assertEqual(run(load(self.path),[10]*3,checked=CHECKED)["cells"],5)
        Image.new("L",(9,8),255).save(self.path / "mask.tif")
        with self.assertRaisesRegex(ValueError,"integer multiple"):
            load(self.path)

    def test_shallow_upper_bound_and_hermite_reference(self):
        rng = random.Random(7331)
        for trial in range(6):
            mesh=grid(4,4,lambda x,y: (30+x+rng.randint(-6,6)/16,30+y+rng.randint(-6,6)/16,
                                       4+rng.randint(-10,10)/4))
            if trial%2:
                mesh[2][0][0]=-1
            flags=self.path/"flags"
            shallow=run(mesh,[70]*3,depth=1,rate=1,dump=flags,checked=CHECKED)
            before,unknown,ref=unpack(flags)
            later=run(mesh,[70]*3,depth=23,rate=1,dump=flags,checked=CHECKED)
            hit,pending,ref2=unpack(flags)
            self.assertLessEqual(before,hit)
            self.assertLessEqual(hit,before|unknown)
            self.assertLessEqual(ref,hit|pending)
            self.assertEqual(ref,ref2)
            self.assertEqual(len(unknown),shallow["uncertain"])
            self.assertEqual(diagonal_count(hit),later["axial_diagonals_hit"])
            self.assertEqual(diagonal_count(ref),later["axial_diagonals_uniform"])
            check(mesh,later)
            # Rebuild the *entire* coarse comparison set in a separate basis.
            nu,nv = later["steps_uv"]
            brute=set()
            for r in range(3):
                for c in range(3):
                    if (trial%2) and not c and not r:
                        continue
                    for a in range(nu+(c==2)):
                        for b in range(nv+(r==2)):
                            pt=point(mesh,c,r,Q(a,nu),Q(b,nv))
                            brute.add(quantize(pt,[70]*3))
            self.assertEqual(ref,brute)

    def test_near_voxel_tie_after_exact_depth(self):
        # Two nearby half-integer crossings 2^-19 apart. A depth-13 mesh misses
        # the narrow band, while fixed-denominator enclosure still finds it.
        mesh=grid(2,2,lambda x,y: (30+x,30+x+2**-19,60+y))
        flags=self.path/"raw"
        low=run(mesh,[100]*3,depth=13,rate=1,dump=flags,checked=CHECKED)
        high=run(mesh,[100]*3,depth=25,rate=1,dump=flags,checked=CHECKED)
        hit,_,_=unpack(flags)
        self.assertGreater(high["hit"],low["hit"])
        self.assertIn((30,31,60),hit)
        self.assertEqual(high["uncertain"],0)
        check(mesh,high)


if __name__=="__main__":
    unittest.main(argv=[sys.argv[0]],verbosity=2)
