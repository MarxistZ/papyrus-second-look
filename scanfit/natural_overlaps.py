"""Post hoc: fit every remaining overlapping start at the original study stride."""
from __future__ import annotations

import csv
import json
from itertools import groupby

from natural import assess_group, requests
from natural_search import Window, arguments, survey
from benchmark import write_csv
from download import SCANS


def run(inputs, out):
    survey(inputs, out)
    windows = []
    with (out / "windows.csv").open(newline="") as stream:
        for r in csv.DictReader(stream):
            sc, stride = r["scroll"], int(r["stride"])
            if (r["direction"] == "inside" or r["selected"] == "True"
                    or stride != SCANS[sc]["stride"]):
                continue
            if r["anchors_cached"] != "False":
                raise ValueError("A potentially covered panel was omitted from the main study")
            windows.append(Window(sc, int(r["turn"]), stride, r["direction"], int(r["row"]),
                                  int(r["col"]), 12, 21, 168))
    trials = []
    for (sc, t, s), group in groupby(windows, key=lambda w: (w.scroll, w.turn, w.stride)):
        trials.extend(assess_group(inputs, sc, t, s, group))
    write_csv(out / "overlaps.csv", [t.record for t in trials])
    eligible = [t for t in trials if t.record["geometry_pass"]]
    (out / "extra_keys.json").write_text(json.dumps(list(requests(inputs, eligible)), indent=2) + "\n")
    print(len(trials), "additional overlaps,", len(eligible), "geometry passes")


if __name__ == "__main__":
    run(*arguments(__doc__))
