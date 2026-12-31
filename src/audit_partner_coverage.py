"""Transpose the list count on selected anchors and recompute with bitset DP."""

import sys
from bisect import bisect_right
from decimal import Decimal, localcontext
from pathlib import Path

from partner_summary import RUNS
from ten_intersections import read


def separation(m):
    with localcontext() as ctx:
        ctx.prec = 80
        D = 1 + int(Decimal(2) ** (Decimal("0.53105") * m))
    assert (D - 1) ** 20000 < 1 << (10621 * m) <= D**20000
    return D


def chains(points, distance, universe):
    # k-th bit set of answer[j] means that second partner k admits a chain
    # of at least j other anchors among this part of the terminal line.
    hist = [[universe] + [0] * 9]
    z = []
    for end, mask in points:
        before = hist[bisect_right(z, end - distance)]
        prev = hist[-1]
        hist.append(
            [universe] + [prev[k] | (mask & before[k - 1]) for k in range(1, 10)]
        )
        z.append(end)
    return hist[-1]


def verify(target, voters, pool, codes, D):
    x = target["v"]
    color = target["type"]
    before = 7 if not color else color + 3

    def good(v, u, j):
        g = abs(v - u)
        return (
            u != v
            and codes[j][g] == 7
            and codes[j - 1][g] == before
            and (j == 1 or not color or codes[0][g] in (3, 4, 5, 6, 7))
        )

    first = [u for u in voters if good(x, u, 1)]
    second = [u for u in pool if good(x, u, 2)]
    assert (len(first), len(second)) == (target["first"], target["second"])
    assert target["repeat"] == len(set(first) & set(second))
    univ = (1 << len(second)) - 1
    single = {u: 1 << j for j, u in enumerate(second)}
    z0 = pool[x][0]
    others = sorted(
        (z, v)
        for v, (z, a, live) in pool.items()
        if v != x and live and a == target["a"]
    )
    masks = {v: sum(single[u] for u in second if good(v, u, 2)) for z, v in others}
    counts = [0] * 4
    for u in first:
        valid = univ ^ single.get(u, 0)
        pts = [(z, masks[v]) for z, v in others if good(v, u, 1)]
        uncut = chains(pts, 0, valid)
        left = chains([(z, b) for z, b in pts if z <= z0 - D], D, valid)
        right = chains([(z, b) for z, b in pts if z >= z0 + D], D, valid)
        for j, r in enumerate((2, 5, 10)):
            covered = 0
            for l in range(r):
                covered |= left[l] & right[r - 1 - l]
            counts[j] += covered.bit_count()
        counts[3] += uncut[9].bit_count()
    assert counts == [target[k] for k in ("two", "five", "ten", "raw")]
    return counts


def audit(run, root):
    m = 96 if run == "reference" else int(run)
    raw = root / run
    D = separation(m)
    paths = read(raw / "ten_paths.csv")
    coverage = read(raw / "coverage.csv")
    codes = [(raw / f"{m}_{j}.codes").read_bytes() for j in range(3)]
    for f in (0, 1):
        rows = [r for r in coverage if r["prefix"] == f and r["matched"]]
        live = {r["v"]: r["live"] for r in rows}
        voters = [r["v"] for r in paths if r["prefix"] == f]
        pool = {
            r["v"]: (r["Z"], r["a"], live[r["v"]])
            for r in paths
            if r["prefix"] == f and r["v"] in live
        }
        for c in range(4):
            choices = [r for r in rows if r["type"] == c and r["live"]]
            x = max(
                choices,
                key=lambda r: (r["raw"] - r["ten"], r["ten"], r["lists"], -r["v"]),
            )
            counts = verify(x, voters, pool, codes, D)
            print(run, f, c, x["v"], counts, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for run in sys.argv[2:] or RUNS:
        audit(run, Path(sys.argv[1]))
