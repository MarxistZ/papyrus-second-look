"""Independent exact-rational check using Hermite basis functions, no C++ worker."""
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import sys

from surfaces import HERE, SAMPLES, load, source


def point(mesh, x, y, u, v, level=0):
    """Return the XYZ point in voxel coordinates as Fractions."""
    w, h, planes = mesh

    def valid(c, r):
        return 0 <= c < w and 0 <= r < h and all(
            p[r*w+c] >= 0 and math.isfinite(p[r*w+c]) for p in planes)

    def axis_value(plane):
        def f(c, r):
            return Q(plane[r*w+c]) / (1 << level)

        def derivative(g, c, r, dc, dr):
            left, right = valid(c-dc, r-dr), valid(c+dc, r+dr)
            if left and right:
                return (g(c+dc, r+dr) - g(c-dc, r-dr)) / 2
            if left:
                return g(c, r) - g(c-dc, r-dr)
            if right:
                return g(c+dc, r+dr) - g(c, r)
            return Q(0)

        def dx(c, r):
            return derivative(f, c, r, 1, 0)

        def dy(c, r):
            return derivative(f, c, r, 0, 1)

        def basis(t):
            return ((1 - 3*t*t + 2*t**3, t*(1-t)**2),
                    (3*t*t - 2*t**3, t*t*(t-1)))

        total = Q(0)
        for j, (py, my) in enumerate(basis(v)):
            for i, (px, mx) in enumerate(basis(u)):
                c, r = x+i, y+j
                if not valid(c, r):
                    raise ValueError("Invalid patch")
                twist = (derivative(dx,c,r,0,1) + derivative(dy,c,r,1,0)) / 2
                total += px * py * f(c,r) + mx * py * dx(c,r)
                total += px * my * dy(c,r) + mx * my * twist
        return total

    return tuple(axis_value(a) for a in planes)


def quantize(xyz, shape_zyx):
    voxel = tuple(math.floor(a + Q(1, 2)) for a in xyz)
    if any(a < 0 for a in xyz) or any(i >= n for i, n in zip(voxel, reversed(shape_zyx))):
        return None
    return voxel


def check(mesh, report):
    w, h, _ = mesh
    x0, y0, x1, y1 = report["window"]
    seen = set()
    for item in report["examples"]:
        c, r, a, b, den, *target = item
        if not (x0 <= c < x1 and y0 <= r < y1 and 0 <= a <= den and 0 <= b <= den and den > 0):
            raise ValueError(f"Outside window: {item}")
        if (a == den and c < w-2) or (b == den and r < h-2):
            raise ValueError(f"Excluded right/bottom edge: {item}")
        xyz = point(mesh, c, r, Q(a, den), Q(b, den), report["level"])
        voxel = quantize(xyz, report["shape_zyx"])
        if voxel != tuple(target) or voxel in seen:
            raise ValueError(f"Invalid or duplicate witness: {item}, got {voxel}")
        seen.add(voxel)
    if len(seen) != min(32, report["witness_only"]):
        raise ValueError("Wrong number of witnesses")
    return len(seen)


def main():
    path = Path(sys.argv[1]) if len(sys.argv)>1 else HERE / "evidence.json"
    reports = json.loads(path.read_text())
    total = 0
    for name, result in reports.items():
        sample = result["input"]
        mesh = load(source(sample))
        shape = [(n + (1 << result["level"]) - 1) >> result["level"]
                 for n in SAMPLES[sample]["shape_zyx"]]
        if result["shape_zyx"] != shape:
            raise ValueError(f"Volume dimensions changed for {name}")
        n = check(mesh, result)
        print(f"{name}: {n} exact rational witnesses checked")
        total += n
    print(f"{total} sampled witnesses verified; no check of exhaustiveness by this script.")


if __name__ == "__main__":
    main()
