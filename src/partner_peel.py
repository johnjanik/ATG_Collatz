"""Exploratory deletion test on the fresh m=96 persistent-partner census.

Start with the exact 75% passers. Relax separation after the first round,
which gives an upper bound on the true survivor set at every subsequent step.
"""

import sys
from collections import defaultdict
from pathlib import Path

from ten_intersections import read, save


def recalculate(active, first, second, pos):
    # Each bit means one possible second partner. Find the second partners
    # with at least ten common anchors for each fixed first partner.
    left = defaultdict(list)
    for x in active:
        for y in first[x]:
            left[y].append(x)
    success = {x: 0 for x in active}
    for y, anchors in left.items():
        if len(anchors) < 10:
            continue
        levels = [-1] + [0] * 10
        for i, x in enumerate(anchors, 1):
            s = second[x]
            for k in range(min(10, i), 0, -1):
                levels[k] |= levels[k - 1] & s
        cover = levels[10]
        if y in pos:
            cover &= ~(1 << pos[y])
        if cover:
            for x in anchors:
                success[x] += (cover & second[x]).bit_count()
    return success


def run(root, dest):
    paths = read(root / "ten_paths.csv")
    rows = [r for r in read(root / "coverage.csv") if r["type"] == 0]
    codes = [(root / f"96_{i}.codes").read_bytes() for i in range(3)]
    a, b, c = codes
    events = []
    for f in (0, 1):
        voters = [r["v"] for r in paths if r["prefix"] == f]
        pos = {r["v"]: i for i, r in enumerate(r for r in rows if r["prefix"] == f)}
        byweight = defaultdict(dict)
        for r in rows:
            if r["prefix"] == f and r["lists"] and 4 * r["ten"] >= 3 * r["lists"]:
                assert r["live"]
                byweight[r["a"]][r["v"]] = r
        for weight, active in sorted(byweight.items()):
            first, second = {}, {}
            for x, row in active.items():
                first[x] = [y for y in voters if a[abs(y - x)] == b[abs(y - x)] == 7]
                second[x] = sum(
                    1 << k
                    for y, k in pos.items()
                    if b[abs(y - x)] == c[abs(y - x)] == 7
                )
                assert (
                    len(first[x]) == row["first"]
                    and second[x].bit_count() == row["second"]
                )
            counts = []
            while active:
                totals = recalculate(active, first, second, pos)
                keep = {
                    x: r for x, r in active.items() if 4 * totals[x] >= 3 * r["lists"]
                }
                assert all(totals[x] <= r["raw"] for x, r in active.items())
                counts.append(len(keep))
                for x, r in active.items():
                    events.append(
                        {
                            "prefix": f,
                            "a": weight,
                            "iteration": 1 + len(counts),
                            "v": x,
                            "lists": r["lists"],
                            "covered_upper": totals[x],
                            "keep": int(x in keep),
                        }
                    )
                if len(keep) == len(active):
                    break
                active = keep
            print(f, weight, len(first), counts, flush=True)
    save(dest / "peeling.csv", events)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
