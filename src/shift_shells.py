"""Integer bounds on the new part of a binary correlation moment."""

import csv
import sys
from array import array
from fractions import Fraction as F
from math import comb
from subprocess import PIPE, Popen

from carry_pressure import ROOT, SCALE, weights

DEPTH = 25
PARAMS = {16: F(".5993"), 9: F(".6293071")}


def correlations(b, tilt):
    w = weights(b, tilt)
    with Popen(
        [ROOT / "build/carry_pairs"], stdin=PIPE, stdout=PIPE, text=True
    ) as child:
        child.stdin.write(" ".join(map(str, [b, *w])) + "\n")
        child.stdin.close()
        c = array("Q", map(int, child.stdout))
        if child.wait():
            raise RuntimeError("cyclic correlations failed")
    assert len(c) == 1 + (1 << (b - 1))
    first = 998244353 if b <= 23 else 2013265921
    assert c[0] == sum(comb(b, i) * x * x for i, x in enumerate(w))
    assert c[0] < first * 3221225473
    assert (
        2 * sum(c) - c[0] - c[-1] == sum(comb(b, i) * x for i, x in enumerate(w)) ** 2
    )
    return c


def increments(c, b, q):
    """Numerators per valuation class. The last class is the zero shift."""
    n = 1 << b
    size = n // 2
    # Use denominator 2 n SCALE^2. Each rounded correlation overshoots
    # by at most 2/SCALE + 1/SCALE^2, so the half difference needs half
    # of that allowance. Shifts t and size-t give the same pair.
    err = n * (2 * SCALE + 1)
    for i in range(b):
        idx = [0] if i == b - 1 else range(1 << i, size // 2 + 1, 2 << i)
        repeats = 1 if i >= b - 2 else 2
        means = sorted(c[t] + c[size - t] for t in idx)
        contrasts = sorted(abs(c[t] - c[size - t]) + err for t in idx)
        value = sum(
            (a + d) ** q + (a - d) ** q - 2 * a**q
            for a, d in zip(means, contrasts, strict=True)
        )
        yield i, repeats * len(idx), repeats * value


def denominator(b, q):
    return (1 << b) * (2 * (1 << b) * SCALE**2) ** q


def rows():
    for q, tilt in PARAMS.items():
        c = correlations(DEPTH, tilt)
        for i, shifts, value in increments(c, DEPTH, q):
            yield DEPTH, q, tilt.numerator, tilt.denominator, i, shifts, value


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        ["depth", "order", "tilt_num", "tilt_den", "valuation", "size", "upper"]
    )
    out.writerows(rows())
