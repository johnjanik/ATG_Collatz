"""Exploratory conditional counts inside the assigned word languages."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import groupby

import exceptional as ex


@cache
def rare_prefix(m, ell, w):
    if 3 ** (10 * w.bit_count() + 7 * ell) >= 2 ** (20 * ell):
        return ell
    for f in range(1, ell + 1):
        z = (w % 2**f).bit_count()
        if 2 ** (1000 * f) >= 2 ** (78 * m) * 3 ** (1000 * z):
            return f
    return 0


def masks(f):
    bits = (1 << f) - 1
    a = (1 << (f // 2)) - 1
    b = sum(1 << i for i in range(0, f, 2))
    return ((a, bits - a), (b, bits - b))


@cache
def deficit(k, w):
    # 2^(k(1-h(w/k))) is rational. Use 0**0=1 at the endpoints.
    if not k:
        return F(1)
    return F(2**k * w**w * (k - w) ** (k - w), k**k)


def summarize(pairs, projections):
    groups = pairs + [z for z in projections if z["design"] == ex.DESIGNS[0]]
    out = []
    for (m, j), rows in groupby(groups, key=lambda z: (z["m"], z["block"])):
        g = list(rows)
        ell = m * (j + 1) // 4 - m * j // 4
        assert len(g) == 2**ell
        totals = {}
        counts = Counter()
        for z in g:
            x = z["word"]
            f = rare_prefix(m, ell, x)
            if not f:
                continue
            counts["marked_words"] += 1
            counts["marked"] += z["n"]
            if ex.reaches(F(2**ell * z["n"], z["N"]), m):
                counts["global"] += z["n"]
            passes = []
            for split in masks(f):
                mask = max(
                    split, key=lambda u: deficit(u.bit_count(), (u & x).bit_count())
                )
                k = mask.bit_count()
                if mask not in totals:
                    parents = Counter()
                    for r in g:
                        parents[r["word"] & ~mask] += r["n"]
                    totals[mask] = parents
                parent = totals[mask][x & ~mask]
                assert parent >= z["n"] > 0
                ratio = F((1 << k) * z["n"], parent)
                passes.append(ex.reaches(ratio, m, rate=20))
            if all(passes):
                counts["conditional"] += z["n"]
                if ex.reaches(F(2**ell * z["n"], z["N"]), m):
                    counts["combined"] += z["n"]
        out.append(
            {
                "m": m,
                "block": j,
                "N": g[0]["N"],
                "eligible": sum(r["n"] for r in g),
                **{
                    key: counts[key]
                    for key in [
                        "marked_words",
                        "marked",
                        "global",
                        "conditional",
                        "combined",
                    ]
                },
            }
        )
    return out


if __name__ == "__main__":
    rows = summarize(ex.load("pairs"), ex.load("lists"))
    ex.save("masks", rows)
    for m in (*ex.PAIRS, *ex.PROJECTIONS):
        print(
            m, [sum(x[key] for x in rows if x["m"] == m) for key in list(rows[0])[3:]]
        )
