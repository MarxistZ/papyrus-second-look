"""Explicit chart selections. Only UV indices rotate; XYZ stays in the scan frame."""
from __future__ import annotations

import numpy as np

from mesh import valid
from solver import Guide


def add_selection(parser):
    region = parser.add_mutually_exclusive_group(required=True)
    for flag, desc in (("--box", "Opening plus collar, or whole panel including anchors"),
                       ("--refit", "Hide this measured rectangle in memory; add a four-site collar")):
        region.add_argument(flag, type=int, nargs=4, metavar=("ROW", "COL", "HEIGHT", "WIDTH"),
                            help=desc + " (zero-based chart coordinates)")
    region.add_argument("--conflict", type=int, metavar="RANK",
                        help="Refit one measured order conflict, ranked by flagged sites (1 = largest)")
    orientation = parser.add_mutually_exclusive_group()
    orientation.add_argument("--panel", action="store_true",
                             help="Already cropped chart: four measured rows then 5–12 missing rows")
    orientation.add_argument("--edge", choices=("up", "down", "left", "right"),
                             help="Missing direction in the original chart. Return a separate oriented panel.")


def selected_box(args):
    if args.conflict is not None:
        return None
    if args.refit is None:
        return args.box
    if args.edge or args.panel:
        raise ValueError("Use --refit only on an enclosed measured rectangle")
    r, c, h, w = args.refit
    return r-4, c-4, h+8, w+8


def conflict_box(xyz, step, guides, rank):
    """Select a measured ROI without searching for a favourable outcome."""
    from conflict_selection import conflicts
    if type(rank) is not int or rank < 1:
        raise ValueError("Conflict rank starts at 1")
    if xyz[..., 0].size > 1_000_000 or any(isinstance(g, TiledGuide) for g in guides):
        raise ValueError("Large chart: specify the measured rectangle with --refit")
    choices = [(count, box) for count, box in conflicts(xyz, step, guides)
               if max(box[2:]) <= 48 and (box[2]-8)*(box[3]-8) <= 1800]
    if rank > len(choices):
        raise ValueError(f"Found {len(choices)} bounded conflict regions; requested rank {rank}")
    count, box = choices[rank-1]
    return box, {"rank": rank, "regions": len(choices), "flagged_sites": int(count)}


def rectangle(xyz, box):
    y, x, h, w = box
    if (not all(isinstance(n, (int, np.integer)) and not isinstance(n, bool) for n in box)
            or not (0 <= y <= xyz.shape[0]-h and 0 <= x <= xyz.shape[1]-w
                    and 9 <= h <= 48 and 9 <= w <= 48)):
        raise ValueError("ROI including collar must lie in the chart and have 9–48 rows and columns")
    return np.s_[y:y+h, x:x+w]


def edge_panel(xyz, box, direction):
    local = xyz[rectangle(xyz, box)]
    if direction not in ("up", "down", "left", "right"):
        raise ValueError("Invalid edge direction")
    if direction in ("left", "right"):
        local = local.transpose(1, 0, 2)
    if direction in ("left", "up"):
        local = local[::-1]
    return local.copy()


def hide_interior(xyz, box):
    region = rectangle(xyz, box)
    if not valid(xyz[region]).all():
        raise ValueError("Refit needs a fully measured rectangle and four intact sites on every side")
    masked = xyz.copy()
    masked[region][4:-4, 4:-4] = -1.
    return masked


class TiledGuide:
    """Keep the nearest measured interior vertex over overlapping row strips.

    Each interior row belongs to a single strip; its neighbouring rows supply
    exactly the same finite differences as a whole-chart normal computation.
    """

    def __init__(self, xyz, step):
        height = max(1, 2_000_000 // xyz.shape[1])
        self.parts = []
        for i in range(0, len(xyz)-2, height):
            strip = xyz[i:i+height+2]
            ok = valid(strip)
            interior = (ok[1:-1, 1:-1] & ok[:-2, 1:-1] & ok[2:, 1:-1]
                        & ok[1:-1, :-2] & ok[1:-1, 2:])
            if interior.any():
                # An insufficiently supported tile must fail, never disappear.
                self.parts.append(Guide(strip, step))
        if not self.parts:
            raise ValueError("Guide has no usable interior")

    def project(self, xyz, normal):
        closest = np.argmin([g.tree.query(xyz)[0] for g in self.parts], axis=0)
        height = np.empty(closest.shape, dtype=float)
        weight = np.empty_like(height)
        for i, g in enumerate(self.parts):
            which = closest == i
            if which.any():
                height[which], weight[which] = g.project(xyz[which], normal[which])
        return height, weight
