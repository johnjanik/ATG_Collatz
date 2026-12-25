"""Suffix tests using only the forced prefix, the common direction and a ternary residue."""

import csv
import sys
from math import fsum

from balanced_paths import CASES, Path


def upper(path, t, trace):
    m, k, h = path.m, path.k, path.h
    d = 3**k
    u = path.u if 3 * path.u <= k * d else path.u - (1 << path.n)
    assert -d < u <= k * d // 3
    direction = [lam * b for _, _, _, _, lam, b, _, _ in trace]
    beta = path.beta
    # Maxima depend on the starting weight and the residue. The signed
    # coefficient used for a hypothetical suffix is common to every lift.
    best = {}
    for w in {w for n, w in path.rows[t].values()}:
        mod = 3 ** (k - w)
        table = {}

        def search(j, weight, c, score, mod=mod, table=table):
            if j == m:
                key = c % mod
                table[key] = max(table.get(key, -float("inf")), score)
                return
            for bit in (0, 1):
                nxt = weight + bit
                if not path.ways(j + 1, nxt):
                    continue
                add = (1 << j) * 3 ** (k - nxt) if bit else 0
                search(j + 1, nxt, c + add, score + direction[j] * (2 * bit - 1 - beta))

        search(t, w, 0, 0.0)
        best[w] = table
    possible = {}
    for v, (_, w) in path.rows[t].items():
        tail = best[w].get((u + (v << (m + h))) % 3 ** (k - w))
        if tail is not None:
            prefix = fsum(
                direction[j] * (path.bit(j) * path.signs[j][v] - beta) for j in range(t)
            )
            possible[v] = prefix + tail
    return possible


def rows():
    for m, k, h, u, flag in CASES:
        path = Path(m, k, h, u, flag)
        _, xs, trace, *_ = path.balance(0)
        z = len(xs)
        joint = {}
        for width in (min(12, m - 1), 8, 5):
            t = m - width
            possible = upper(path, t, trace)
            assert all(v in possible and possible[v] >= xs[v] - 1e-10 for v in xs)
            if not joint:
                joint = possible
            else:
                joint = {
                    v: min(x, possible[v]) for v, x in joint.items() if v in possible
                }
            avg = fsum(xs.values()) / z
            cap = fsum(sorted(joint.values(), reverse=True)[:z]) / z
            assert avg <= cap + 1e-10
            yield [
                m,
                k,
                h,
                u,
                int(flag),
                t,
                z,
                len(path.rows[t]),
                len(possible),
                len(joint),
                f"{cap:.8f}",
                f"{avg:.8f}",
            ]


HEADER = [
    "m",
    "k",
    "h",
    "u",
    "profile",
    "split",
    "Z",
    "prefix",
    "admitted",
    "joint",
    "top_mean",
    "actual_mean",
]
if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
