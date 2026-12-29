"""Recompute fixed coverage comparisons on four public Herculaneum meshes."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from PIL import Image, ImageColor, ImageDraw, ImageFont

from check_witness import check
from surfaces import HERE, SAMPLES, source, load
from voxelize import blocks, run


def xyz_sets(path):
    hit, ref = set(), set()
    for (bx,by,bz), raw in blocks(path):
        for k, val in enumerate(raw):
            if val & 5:
                point = (32*bx+k%32, 32*by+k//32%32, 32*bz+k//1024)
                if val & 1:
                    hit.add(point)
                if val & 4:
                    ref.add(point)
    return hit, ref


def diagonals(mask):
    for x,y,z in mask:
        for d in [-1, 1]:
            if ((x+d,y+1,z) in mask and (x+d,y,z) not in mask and (x,y+1,z) not in mask):
                yield min(x, x+d), y, z


def zoom(name, mesh, path, report):
    hit, ref = xyz_sets(path)
    before, after = list(diagonals(ref)), list(diagonals(hit))
    if (len(hit),len(ref),len(before),len(after)) != (
            report["hit"],report["uniform"],report["axial_diagonals_uniform"],report["axial_diagonals_hit"]):
        raise RuntimeError("Independent Python set counts disagree with worker")
    if len(hit-ref) != report["witness_only"] or len(ref-hit) != report["uniform_only"]:
        raise RuntimeError("Set difference disagrees with worker")
    for item in report["examples"]:
        p = tuple(item[-3:])
        if p not in hit or p in ref:
            raise RuntimeError(f"Expected a newly covered voxel at {p}")
    # Show the nearest ambiguous square in the baseline. The numbers in the
    # caption count every axial slice of the 16x16-cell window.
    w,h,axes = mesh
    mid = tuple(int(a[(h//2)*w+w//2]+0.5) for a in axes)
    def key(p):
        return sum((i-j)**2 for i,j in zip(p, mid)), p
    x,y,z = min(before, key=key) if before else mid
    report["zoom_xyz"] = [x,y,z]
    panels = []
    for layer in range(3):
        im = Image.new("RGB",(70,36),"#112434")
        for j in range(36):
            for i in range(70):
                p = x+i-34, y+j-17, z
                if layer == 2 and p in hit and p not in ref:
                    color = "#ffad42"
                elif p in (ref if layer == 0 else hit):
                    color = "#617d8a" if layer==2 else "#d9eff5"
                else:
                    continue
                im.putpixel((i,j), ImageColor.getrgb(color))
        im = im.resize((350,180), Image.Resampling.NEAREST)
        ImageDraw.Draw(im).rectangle((165,80,184,99), outline="#52bdb2", width=1)
        panels.append(im)
    return name, z, panels, len(before), len(after), len(hit-ref)


def figure(rows, path):
    out = Image.new("RGB",(1120,1190),"#fbfbf9")
    d = ImageDraw.Draw(out)
    def text(x,y,value,size=18,color="#183241"):
        d.text((x,y), value, fill=color, font=ImageFont.load_default(size=size))
    text(22,14,"Which voxels does a traced papyrus sheet touch?",31)
    text(22,58,"Native resolution. One central 16 x 16 cell window per public mesh. Counts span all axial slices.",18)
    for i,label in enumerate(["Quarter-voxel grid (local)", "Adaptive: witnessed hits", "Added voxels in orange"]):
        text(22+362*i,104,label,21)
    for k,(name,z,panels,before,after,new) in enumerate(rows):
        top = 139+k*247
        text(22,top, f"{name}     Z = {z}     |     {new:,} added voxels     |     axial 2 x 2 diagonal contacts: {before:,} to {after:,}",18)
        for i,panel in enumerate(panels):
            out.paste(panel,(22+362*i,top+31))
    text(22,1121,"Each zoom marks the baseline diagonal closest to the central vertex. These are mesh labels, not CT or ink.",17)
    text(22,1150,"Data: Vesuvius Challenge - CT Scans of Herculaneum Papyri, CC BY-NC 4.0. Derived mask views; see README for details.",16)
    out.save(path)


def experiment(draw=False):
    results = {}
    rows = []
    for name,desc in SAMPLES.items():
        mesh = load(source(name))
        w,h,_ = mesh
        def case(suffix, *, level=0, half=None, local=False, dump=None):
            window = None if half is None else (w//2-half,h//2-half,w//2+half,h//2+half)
            result = run(mesh,desc["shape_zyx"],window=window,level=level,depth=28,
                         rate=4,global_reference=not local,dump=dump)
            result["input"] = name
            result["verified_examples"] = check(mesh, result)
            label = name + "_" + suffix
            results[label] = result
            print(label, {k:v for k,v in result.items() if k != "examples"},flush=True)
            return result
        with TemporaryDirectory(dir=HERE/".build") as tmp:
            path = Path(tmp)/"crop"
            crop = case("central16_local", half=8,local=True,dump=path)
            rows.append(zoom(name, mesh, path, crop))
        # A small native window uses the *whole mesh* to select sampling rates,
        # even on Paris 4, whose longest valid edge exceeds 580 voxels.
        case("central4_global", half=2)
        if name == "PHerc0211":
            case("full_native")
        if name != "PHercParis4":
            case("full_div8", level=3)
    if draw:
        figure(rows,HERE/"axial.png")
    return results


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    modes = p.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write",action="store_true",help="replace local evidence.json and axial.png")
    modes.add_argument("--check",action="store_true",help="recompute without overwriting the record")
    a = p.parse_args()
    path = HERE / "evidence.json"
    records = experiment(draw=a.write)
    if a.write:
        path.write_text(json.dumps(records,indent=2) + "\n")
    elif records != json.loads(path.read_text()):
        raise SystemExit("Mismatch: inspect before replacing evidence.json")
    print(f"Verified {len(records)} cases, {sum(r['verified_examples'] for r in records.values())} rational witnesses.")
