"""Two-column signed array counts with and without the terminal quotient."""

import csv
import sys
from collections import Counter
from itertools import combinations
from math import comb

# The cut h, total weight k and starting weight W are all chosen exactly.
LENGTHS = range(140, 301, 10)


def parameters(m):
    for k in range((636 * m) // 1000 + 1):
        if 3**k < 1 << m:
            continue
        h = (m**m // (k**k * (m - k) ** (m - k))).bit_length() - 1
        w = next(j for j in range(k + 1) if 3**j >= 1 << h)
        n = ((3 + k) * 3**k // 3).bit_length()
        yield (m, k, h, w, n)


def support(m, k, h, w):
    r = k - w
    for pos in combinations(range(m - h), r):
        if any(3 ** (w + j) < 1 << (h + i) for j, i in enumerate(pos)):
            continue
        word = sum(1 << i for i in pos)
        S = sum((1 << i) * 3 ** (r - 1 - j) for j, i in enumerate(pos))
        yield word, S


def counts(m, k, h, w, n):
    masks, constants = zip(*support(m, k, h, w))
    # The ordered pair count at displacement t, before the ninth power.
    exact = Counter((x - y) % (1 << (n - h)) for x in constants for y in constants)
    projected = Counter()
    for t, c in exact.items():
        projected[t % (1 << (m - h))] += c
    xor = Counter(x ^ y for x in masks for y in masks)
    for hist in (exact, projected, xor):
        assert hist[0] == len(masks) and sum(hist.values()) == len(masks) ** 2

    def off(hist):
        return sum(c**9 for t, c in hist.items() if t)

    def distinct(hist):
        return sum(comb(c, 9) for t, c in hist.items() if t)

    return (
        m,
        k,
        h,
        w,
        n,
        len(masks),
        off(xor),
        off(projected),
        off(exact),
        distinct(projected),
        distinct(exact),
    )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "m",
            "k",
            "h",
            "W",
            "n",
            "size",
            "xor",
            "projected",
            "exact",
            "projected_subsets",
            "exact_subsets",
        ]
    )
    for m in LENGTHS:
        for args in parameters(m):
            out.writerow(counts(*args))
