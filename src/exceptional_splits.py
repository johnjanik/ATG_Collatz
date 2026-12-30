"""Exploratory threshold crossings on two partial readings of each block."""

from collections import Counter
from itertools import groupby

import exceptional as ex


def crossings(hist, bits):
    """A node is positive when more than 52% of its starts go to the odd child."""
    counts = [0] * len(hist)
    seen = 0
    for b in bits:
        children = Counter()
        for x, n in enumerate(hist):
            children[x & (seen | b)] += n
        for x in range(len(hist)):
            lo = x & seen
            odd, even = children[lo | b], children[lo]
            counts[x] += 12 * odd > 13 * even
        seen |= b
    return counts


def summarize(pairs, intervals, projections):
    groups = [
        dict(z, high=y["high"]) for z, y in zip(pairs, intervals, strict=True)
    ] + [z for z in projections if z["design"] == ex.DESIGNS[0]]
    rows = []
    for (m, j), g in groupby(groups, key=lambda z: (z["m"], z["block"])):
        t = list(g)
        ell = m * (j + 1) // 4 - m * j // 4
        hist = [z["n"] for z in t]
        assert [z["word"] for z in t] == list(range(1 << ell))
        assert sum(z["high"] for z in t) == t[0]["B"]
        bits = [1 << i for i in range(ell)]
        r = (24 * ell + 24) // 25
        fw, rv = crossings(hist, bits[:r]), crossings(hist, bits[::-1][:r])
        d = {
            "m": m,
            "block": j,
            "N": t[0]["N"],
            "B": t[0]["B"],
            "eligible": sum(hist),
            "length": ell,
            "read": r,
        }
        for name, cs in [
            ("forward", fw),
            ("reverse", rv),
            ("both", list(map(min, fw, rv))),
        ]:
            d[name + "_peak"] = max(cs)
            d[name] = sum(z["n"] for z, v in zip(t, cs) if 25 * v >= ell)
            d[name + "_high"] = sum(z["high"] for z, v in zip(t, cs) if 25 * v >= ell)
        rows.append(d)
    return rows


if __name__ == "__main__":
    rows = summarize(ex.load("pairs"), ex.load("intervals"), ex.load("lists"))
    ex.save("splits", rows)
    for m, g in groupby(rows, key=lambda z: z["m"]):
        t = list(g)
        print(
            m,
            [max(z[k + "_peak"] for z in t) for k in ("forward", "reverse", "both")],
            [sum(z[k] for z in t) for k in ("forward", "reverse", "both", "both_high")],
        )
