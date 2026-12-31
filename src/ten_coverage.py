"""Exploratory list coverage for each high anchor in the two m=96 slices."""

import csv
import sys
from collections import defaultdict
from pathlib import Path

from ten_intersections import read, save


def coverage(data, raw):
    paths = read(data / "ten_paths.csv")
    codes = [(raw / f"96_{j}.codes").read_bytes() for j in range(3)]
    with (data / "ten_joint.csv").open() as source:
        checks = {
            (int(r["prefix"]), int(r["color"])): int(r["ten"])
            for r in csv.DictReader(source)
            if r["mode"] == "fixed"
        }
    out = []
    for p in read(data / "ten_populations.csv"):
        f = p["prefix"]
        assert (p["m"], p["k"]) == (96, 108)
        first = [r for r in paths if r["prefix"] == f]
        last = [r for r in first if r["bits"] == 7 and r["q2"] == 3]
        groups = defaultdict(list)
        for r in last:
            if r["a"] >= p["k"]:
                groups[r["a"]].append(r["v"])
        # List all partners of every anchor. Use their transposed bit sets
        # to count which lists also have at least nine other completions.
        support = defaultdict(set)
        for a, anchors in sorted(groups.items()):
            n = len(anchors)
            masks = defaultdict(lambda: defaultdict(int))
            degree = defaultdict(lambda n=n: [0] * n)
            for j, choices in enumerate((first, last), start=1):
                earlier, later = codes[j - 1 : j + 1]
                for i, v in enumerate(anchors):
                    bit = 1 << i
                    for partner in choices:
                        u = partner["v"]
                        g = abs(u - v)
                        if later[g] != 7 or not 4 <= earlier[g] <= 6:
                            continue
                        color = earlier[g] - 3
                        degree[j, color][i] += 1
                        masks[j, color][u] |= bit
            for c in (1, 2, 3):
                left, right = masks[1, c], masks[2, c]
                # The same partner cannot both pass and fail at query 1.
                assert all(not left[u] & right.get(u, 0) for u in left)
                joint = [0] * n
                r10 = [(u, b) for u, b in right.items() if b.bit_count() >= 10]
                for y, b in left.items():
                    if b.bit_count() < 10:
                        continue
                    for z, d in r10:
                        both = b & d
                        if both.bit_count() < 10:
                            continue
                        assert y != z
                        support[c].add((y, z))
                        while both:
                            bit = both & -both
                            joint[bit.bit_length() - 1] += 1
                            both ^= bit
                for i, v in enumerate(anchors):
                    l1, l2 = degree[1, c][i], degree[2, c][i]
                    out.append(
                        {
                            "m": 96,
                            "prefix": f,
                            "a": a,
                            "v": v,
                            "color": c,
                            "first": l1,
                            "second": l2,
                            "lists": l1 * l2,
                            "extend": joint[i],
                        }
                    )
        for c in (1, 2, 3):
            assert len(support[c]) == checks[f, c]
    save(data / "ten_coverage.csv", out)
    print("Partner lists tallied for", len(out) // 3, "high anchors.")


if __name__ == "__main__":
    coverage(*map(Path, sys.argv[1:]))
