"""Exact intersections for the three-query test. Python integers as bit sets."""

import csv
import sys
from collections import Counter
from pathlib import Path


def read(path):
    with open(path) as source:
        return [{k: int(v) for k, v in r.items()} for r in csv.DictReader(source)]


def save(path, rows):
    with open(path, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def maximize(left, right, masks):
    """Each neighbor has a bit set of anchors. Ties by (left v,right v,a)."""
    maximum, best, bestmask = 0, (0, 0, -1), 0
    witnesses = hits = 0
    for u, umask in sorted(left.items()):
        for v, vmask in right:
            if u == v:
                assert not umask & vmask  # success and failure at query 1
                continue
            joint = umask & vmask
            if not joint:
                continue
            pick = max(
                ((joint & mask).bit_count(), -a, joint & mask)
                for a, mask in masks.items()
            )
            z, negative_a, common = pick
            hits += z > 0
            witnesses += z >= 10
            if z > maximum:
                maximum, best, bestmask = z, (u, v, -negative_a), common
    return hits, witnesses, maximum, *best, bestmask


def family(m, f, k, first, codes, events, joint, counts):
    anchor = [r for r in first if r["bits"] == 7 and r["q2"] == 3]
    bits = [(1 << i, r["a"]) for i, r in enumerate(anchor)]
    high = sum(x for x, a in bits if a >= k)
    by_weight = {a: 0 for _, a in bits if a >= k}
    for bit, a in bits:
        if a >= k:
            by_weight[a] |= bit
    masks = {
        "all": {-1: (1 << len(bits)) - 1},
        "high": {-1: high},
        "fixed": by_weight or {-1: 0},
    }
    by_step = []
    for j, neighbors in enumerate((first, anchor), start=1):
        colors = {c: {} for c in range(1, 4)}
        hist = Counter()
        for row in neighbors:
            u = row["v"]
            for i, x in enumerate(anchor):
                g = abs(u - x["v"])
                if not g:
                    continue
                a, b = codes[j - 1][g], codes[j][g]
                assert 2 <= a <= 7 and 2 <= b <= 7
                hist[a, b] += 1
                if b == 7 and 4 <= a <= 6:
                    d = colors[a - 3]
                    d[u] = d.get(u, 0) | (1 << i)
        for (a, b), n in sorted(hist.items()):
            counts.append(
                {"m": m, "prefix": f, "j": j, "before": a, "after": b, "edges": n}
            )
        for c, d in colors.items():
            active = 0
            for mask in d.values():
                active |= mask
            events.append(
                {
                    "m": m,
                    "prefix": f,
                    "j": j,
                    "color": c,
                    "anchors": len(anchor),
                    "high": high.bit_count(),
                    "partners": len(neighbors),
                    "edges": sum(mask.bit_count() for mask in d.values()),
                    "active": active.bit_count(),
                    "active_high": (active & high).bit_count(),
                    "active_partners": len(d),
                }
            )
        by_step.append(colors)
    for c in range(1, 4):
        left, right = (x[c] for x in by_step)
        right = sorted(right.items())
        for mode, mask in masks.items():
            hits, ten, maximum, u, v, a, b = maximize(left, right, mask)
            witnesses = [str(r["v"]) for i, r in enumerate(anchor) if (b >> i) & 1]
            joint.append(
                {
                    "m": m,
                    "prefix": f,
                    "color": c,
                    "mode": mode,
                    "pairs": hits,
                    "ten": ten,
                    "maximum": maximum,
                    "y1": u,
                    "y2": v,
                    "weight": a,
                    "anchors": " ".join(witnesses[:10]),
                }
            )


def generate(data, raw):
    rows = read(data / "ten_paths.csv")
    pop = read(data / "ten_populations.csv")
    events, joint, counts = [], [], []
    for m in (76, 80, 84):
        codes = [(raw / f"{m}_{j}.codes").read_bytes() for j in range(3)]
        for f in range(2):
            first = [r for r in rows if r["m"] == m and r["prefix"] == f]
            k = next(r["k"] for r in pop if r["m"] == m and r["prefix"] == f)
            family(m, f, k, first, codes, events, joint, counts)
    for name, table in zip(["events", "joint", "transitions"], [events, joint, counts]):
        save(data / f"ten_{name}.csv", table)


if __name__ == "__main__":
    generate(*map(Path, sys.argv[1:]))
