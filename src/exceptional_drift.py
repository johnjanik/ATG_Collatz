"""Explore the predictable number of ones on both readings of a rare prefix."""

from collections import Counter
from fractions import Fraction as F
from itertools import groupby

import exceptional as ex
from exceptional_masks import rare_prefix


def predictions(histogram, order):
    """Sum exact empirical one-probabilities along each conditional path."""
    scores = [F(0)] * len(histogram)
    seen = 0
    total = sum(histogram)
    for bit in order:
        counts = Counter()
        for x, count in enumerate(histogram):
            counts[x & (seen | bit)] += count
        mean = F(0)
        for x, count in enumerate(histogram):
            low = x & seen
            prob = F(counts[low | bit], counts[low] + counts[low | bit])
            scores[x] += prob
            mean += count * prob
        assert mean == sum(n for w, n in enumerate(histogram) if w & bit)
        assert sum(counts.values()) == total
        seen |= bit
    return scores


def summarize(pairs, projections):
    groups = pairs + [z for z in projections if z["design"] == ex.DESIGNS[0]]
    out = []
    for (m, j), rows in groupby(groups, key=lambda z: (z["m"], z["block"])):
        g = list(rows)
        ell = m * (j + 1) // 4 - m * j // 4
        assert [z["word"] for z in g] == list(range(2**ell))
        hist = [z["n"] for z in g]
        targets = [(x, rare_prefix(m, ell, x)) for x in range(len(hist))]
        forecasts = {}
        for f in {v for _, v in targets} - {0}:
            marginal = [sum(hist[x :: 2**f]) for x in range(2**f)]
            bits = [1 << i for i in range(f)]
            forecasts[f] = (
                predictions(marginal, bits),
                predictions(marginal, reversed(bits)),
            )
        for direction in ("heavy", "drop"):
            mass = Counter()
            best = [F(-1)] * 3
            for x, f in targets:
                if not f:
                    continue
                heavy = 3 ** (10 * x.bit_count() + 7 * ell) >= 2 ** (20 * ell)
                if heavy != (direction == "heavy"):
                    continue
                bias = [
                    (1 if heavy else -1) * (u[x % (1 << f)] / f - F(1, 2))
                    for u in forecasts[f]
                ]
                bias.append(min(bias))
                mass["eligible"] += hist[x]
                for i, k in enumerate(("forward", "reverse", "both")):
                    best[i] = max(best[i], bias[i])
                    if bias[i] >= (F(".0208") if heavy else F(".024")):
                        mass[k] += hist[x]
            if mass["eligible"]:
                out.append(
                    dict(
                        m=m,
                        block=j,
                        direction=direction,
                        **{
                            k: mass[k]
                            for k in ("eligible", "forward", "reverse", "both")
                        },
                        **{
                            k + "_max_ppb": int(v * 10**9 // 1)
                            for k, v in zip(("forward", "reverse", "both"), best)
                        },
                    )
                )
    return out


if __name__ == "__main__":
    rows = summarize(ex.load("pairs"), ex.load("lists"))
    ex.save("drift", rows)
    for m in (*ex.PAIRS, *ex.PROJECTIONS):
        for direction in ("heavy", "drop"):
            t = [z for z in rows if z["m"] == m and z["direction"] == direction]
            print(
                m,
                direction,
                [
                    sum(x[k] for x in t)
                    for k in ("eligible", "forward", "reverse", "both")
                ],
                [
                    max(x[k + "_max_ppb"] for x in t)
                    for k in ("forward", "reverse", "both")
                ],
            )
