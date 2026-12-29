"""CT-aligned crops and optional comparison against pinned vc_reader C++ kernels."""
import argparse
import json
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from numcodecs import Blosc
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi

from inputs_ct import BRICKS, COMMIT, brick_file, items, verify
from surfaces import HERE, SAMPLES, load, source, wire
from voxelize import blocks, run

RESULT = HERE / "ct_evidence.json"
SIZE = 128
KERNEL = ndi.generate_binary_structure(3, 1)


def upstream(mesh, shape, window, steps, file):
    """Use the unmodified upstream point + finite-difference kernels, not its CLI."""
    args = [*reversed(shape), *window, *steps, file]
    p = subprocess.run([HERE/".build/upstream_probe", *map(str, args)], input=wire(mesh),
                       check=True, stdout=subprocess.PIPE)
    return int(p.stdout)


def read_reference(file):
    # Coordinates → little-endian packed 32^3 hit bits.
    data = {}
    with file.open("rb") as f:
        while header := f.read(12):
            pos = struct.unpack("<iii", header)
            payload = f.read(4096)
            if len(payload) != 4096 or pos in data:
                raise ValueError("Truncated or repeated reference block")
            data[pos] = payload
    return data


def reference_block(packed):
    if packed is None:
        return np.zeros(32768, dtype=bool)
    return np.unpackbits(np.frombuffer(packed, np.uint8), bitorder="little").view(bool)


def compare_sparse(dump, reference):
    """Whole-surface set differences without materialising a dense rectangle."""
    result = {k: 0 for k in ("witnessed", "uniform", "upstream", "witnessed_not_upstream",
                             "upstream_not_witnessed", "uniform_not_upstream", "upstream_not_uniform")}
    examples = []
    for pos, raw in blocks(dump):
        p = np.frombuffer(raw, np.uint8)
        hit, uniform = (p & 1) != 0, (p & 4) != 0
        sample = reference_block(reference.pop(pos, None))
        if len(examples) < 8:
            for k in np.flatnonzero(sample & ~hit)[:8-len(examples)]:
                examples.append([32*pos[0]+int(k)%32, 32*pos[1]+int(k)//32%32, 32*pos[2]+int(k)//1024])
        result["witnessed"] += np.count_nonzero(hit)
        result["uniform"] += np.count_nonzero(uniform)
        result["upstream"] += np.count_nonzero(sample)
        result["witnessed_not_upstream"] += np.count_nonzero(hit & ~sample)
        result["upstream_not_witnessed"] += np.count_nonzero(sample & ~hit)
        result["uniform_not_upstream"] += np.count_nonzero(uniform & ~sample)
        result["upstream_not_uniform"] += np.count_nonzero(sample & ~uniform)
    outside = sum(int.from_bytes(b, "little").bit_count() for b in reference.values())
    for name in ("upstream", "upstream_not_witnessed", "upstream_not_uniform"):
        result[name] += outside
    return dict({k: int(v) for k, v in result.items()}, upstream_only_examples_xyz=examples,
                upstream_hits_outside_dump=outside)


def full_comparison(scratch):
    name = "PHerc0211"
    mesh = load(source(name))
    shape = SAMPLES[name]["shape_zyx"]
    dump, ref = scratch/"whole-dump", scratch/"whole-ref"
    report = run(mesh, shape, rate=4, depth=28, dump=dump)
    count = upstream(mesh, shape, report["window"], report["steps_uv"], ref)
    if count != report["sample_queries"] or report["uncertain"] != 0:
        raise ValueError("Unexpected sampling geometry or ambiguous comparison")
    result = compare_sparse(dump, read_reference(ref))
    if (result["uniform"], result["witnessed"]) != (report["uniform"], report["hit"]):
        raise ValueError("Mismatch in sparse counts")
    return dict(result, mesh=name, steps_uv=report["steps_uv"], valid_queries=count)


def ct_cube(name, coord):
    raw = brick_file(name, coord).read_bytes()
    if name == "PHerc0172":
        target = np.empty((SIZE,)*3, np.uint8)
        Blosc().decode(raw, out=target)
        return target
    return np.frombuffer(raw, np.uint8).reshape((SIZE,)*3)


def region(block, start):
    dz, dy, dx = [int(c)*32 - int(s) for c, s in zip(reversed(block), start)]
    if not all(0 <= x < SIZE for x in (dz, dy, dx)):
        return None
    return np.s_[dz:dz+32, dy:dy+32, dx:dx+32]


def local_masks(dump, reference, start):
    flags = np.zeros((SIZE,)*3, np.uint8)
    sample = np.zeros_like(flags, bool)
    for block, raw in blocks(dump):
        dest = region(block, start)
        if dest is not None:
            flags[dest] = np.frombuffer(raw, np.uint8).reshape(32, 32, 32)
    for block, raw in reference.items():
        dest = region(block, start)
        if dest is not None:
            sample[dest] = reference_block(raw).reshape(32, 32, 32)
    return (flags & 1) != 0, (flags & 4) != 0, sample


def diagonal(mask):
    a, b = mask[..., :-1, :-1], mask[..., 1:, 1:]
    c, d = mask[..., :-1, 1:], mask[..., 1:, :-1]
    return (a & b & ~c & ~d) | (c & d & ~a & ~b)


def bridge(mask):
    """A cheap alternative: fill one pixel per axial checkerboard.

    Use the candidate with more occupied face neighbours in 3D, breaking
    ties towards the top row. All choices use the same unmodified input.
    """
    result = mask.copy()
    z, y, x = np.nonzero(diagonal(mask))
    top = x + mask[z, y, x].astype(int)
    bottom = x + 1 - (top - x)
    neighbours = ndi.convolve(mask.astype(np.uint8), KERNEL.astype(np.uint8), mode="constant")
    pick = neighbours[z, y, top] < neighbours[z, y+1, bottom]
    result[z, y+pick, np.where(pick, bottom, top)] = True
    return result


def axial_cost(shared, support):
    """One best-placed four-connected seed per eight-connected reference group.

    Targets are the SAME pixels for all supports, z slices handled separately.
    Also count reference groups joined by a common reachable component.
    """
    missed = extra_seeds = groups = merges = 0
    if np.any(shared & ~support):
        raise ValueError("The reference points must be supported")
    for target, layer in zip(shared, support):
        if not target.any():
            continue
        ref, n = ndi.label(target, structure=np.ones((3, 3), bool))
        path, _ = ndi.label(layer)
        # Each pair records how many target pixels in one 8-component
        # can be reached by a single 4-connected path.
        pairs, counts = np.unique(np.stack((ref[target], path[target]), axis=1),
                                  return_counts=True, axis=0)
        best = np.zeros(n+1, dtype=np.int64)
        np.maximum.at(best, pairs[:, 0], counts)
        missed += int(counts.sum() - best.sum())
        extra_seeds += len(counts)-n
        groups += n
        merges += len(counts)-len(np.unique(pairs[:, 1]))
    return {"targets": int(shared.sum()), "groups8": groups, "unreached": missed,
            "extra_seed_incidents": extra_seeds, "cross_group_links": merges}


def describe(target, support, hit):
    return {"positive": int(support.sum()), "diagonals": int(diagonal(support).sum()),
            "missed_geometric": int((hit & ~support).sum()),
            "outside_geometry": int((support & ~hit).sum()),
            "components6": int(ndi.label(support)[1]), "axial": axial_cost(target, support)}


def view_row(name, ct, start, center, sample, hit, dilated):
    # Select a zoom deterministically; only illustrations depend on this choice.
    square = diagonal(sample)
    # The coarsest scan contains extensive zero-valued regions. Keep them
    # in all metrics; require local signal for the illustrative zoom only.
    active = ndi.maximum_filter(ct, size=(1, 5, 5))[:, :-1, :-1] > 0
    sites = np.argwhere(square & active)
    if len(sites):
        chosen = sites[np.argmin(np.square(sites-center).sum(axis=1))]
    else:
        chosen = center
    z, y, x = map(int, chosen)
    left, top = max(0, min(64, x-31)), max(0, min(84, y-21))
    index = np.s_[z, top:top+44, left:left+64]
    dark, light = np.percentile(ct, [2, 99.7])
    gray = np.clip((ct[index].astype(float)-dark)*(255/max(1., light-dark)), 0, 255)
    image = np.repeat(gray[..., None], 3, axis=2)
    panels = []
    for mask in (None, sample, hit, dilated):
        canvas = image.copy()
        if mask is not None:
            canvas[mask[index]] = (0, 213, 223)
            canvas[(mask & ~sample & hit)[index]] = (255, 173, 24)
            canvas[(mask & ~hit)[index]] = (240, 73, 136)
        panels.append(Image.fromarray(canvas.astype(np.uint8)).resize((320, 220), Image.Resampling.NEAREST))
    return name, (z+start[0], top+start[1], left+start[2]), panels


def draw(rows):
    fig = Image.new("RGB", (1360, 1282), "#fafbf9")
    g = ImageDraw.Draw(fig)
    def text(x, y, s, size=19, color="#102d3b"):
        g.text((x, y), s, font=ImageFont.load_default(size=size), fill=color)
    text(24, 13, "How far does a traced surface extend in a CT slice?", 33)
    text(24, 62, "Cyan: sampled trace.   Orange: newly covered.   Pink: outside the interpolated patch.   One cell = one native voxel.", 19)
    for i, s in enumerate(("Raw CT", "vc_reader sampling", "Adaptive coverage", "6-neighbour dilation")):
        text(24+330*i, 103, s, 22)
    for j, (name, xyz, panels) in enumerate(rows):
        top = 146 + j*264
        z, y, x = xyz
        text(24, top, f"{name}   /   Z {z}      top left X {x}, Y {y}", 18)
        for i, im in enumerate(panels):
            fig.paste(im, (24+i*330, top+28))
    text(24, 1207, "Nearest sampled diagonal with local CT signal. Middle column except Paris 4 (Q3; many zero voxels). 16 x 16 mesh cells.", 18)
    text(24, 1239, "Vesuvius Challenge - CT Scans of Herculaneum Papyri, CC BY-NC 4.0. Derived views. Credits and methods in README.", 17)
    fig.save(HERE/"ct_comparison.png")


def case(name, mesh, index, scratch, output=None):
    w, h, axes = mesh
    shape = SAMPLES[name]["shape_zyx"]
    c = w*index//4
    r = h*3//4 if name == "PHercParis4" else h//2
    window = (c-8, r-8, c+8, r+8)
    coord = BRICKS[name][index-1][0]
    start = np.asarray(coord)*SIZE
    point = np.array([int(a[r*w+c]+.5) for a in reversed(axes)])
    if tuple(point//SIZE) != coord:
        raise ValueError("Anchor is outside pinned CT cube")
    ct = ct_cube(name, coord)
    dump, ref = scratch/"mask", scratch/"float"
    report = run(mesh, shape, rate=4, global_reference=False, depth=28, window=window, dump=dump)
    count = upstream(mesh, shape, window, report["steps_uv"], ref)
    if count != report["sample_queries"] or report["uncertain"] or report["uniform_only"]:
        raise ValueError("Unmatched query domain or incomplete coverage")
    hit, uniform, sample = local_masks(dump, read_reference(ref), start)
    target = sample & hit
    dilated = ndi.binary_dilation(sample, structure=KERNEL)
    if not target.any() or (uniform & ~hit).any():
        raise ValueError("No common target or geometric inconsistency")
    masks = {"upstream": sample, "adaptive": hit, "dilated": dilated, "bridge": bridge(sample)}
    new = hit & ~sample
    def intensity(selection):
        # Integer numerator and denominator for pooled means.
        return {"sum_uint8": int(ct[selection].sum()), "n": int(selection.sum()),
                "nonzero": int(np.count_nonzero(ct[selection]))}
    metrics = {key: describe(target, layer, hit) for key, layer in masks.items()}
    result = {"mesh": name, "quarter": index, "window": list(window),
              "start_zyx": start.tolist(), "anchor_zyx": point.tolist(),
              "steps_uv": report["steps_uv"], "valid_queries": count,
              "uncertain": report["uncertain"], "uniform": int(uniform.sum()),
              "metrics": metrics, "ct": {"common": intensity(target), "new": intensity(new),
                                         "dilation_only": intensity(dilated & ~hit & ~sample)}}
    if output:
        np.savez_compressed(output / f"{name}_q{index}.npz", ct=ct, origin_zyx=start,
                            pitch_um=SAMPLES[name]["micrometers"], cell_window=window,
                            uniform=uniform, **masks)
    return result, view_row(name, ct, start, point-start, sample, hit, dilated)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    p.add_argument("--crops", type=Path, help="also save aligned private .npz crops in a NEW directory")
    args = p.parse_args()
    for item in items():
        verify(item)
    if args.crops:
        args.crops.mkdir(exist_ok=False)
    data, rows = {"vendor_commit": COMMIT, "cases": []}, []
    with TemporaryDirectory(dir=HERE/".build") as tmp:
        scratch = Path(tmp)
        for name in BRICKS:
            mesh = load(source(name))
            for index in (1, 2, 3):
                result, row = case(name, mesh, index, scratch, args.crops)
                data["cases"].append(result)
                if index == (3 if name == "PHercParis4" else 2):
                    rows.append(row)
                print(name, index, {k: [v["positive"], v["axial"]["unreached"]]
                                    for k, v in result["metrics"].items()}, flush=True)
        data["whole"] = full_comparison(scratch)
    print("Whole segment:", data["whole"], flush=True)
    if args.write:
        draw(rows)
        RESULT.write_text(json.dumps(data, indent=2) + "\n")
    elif data != json.loads(RESULT.read_text()):
        raise SystemExit("Different result. Inspect before changing the stored report.")
    print("Verified complete surface and 12 native CT cubes.")


if __name__ == "__main__":
    main()
