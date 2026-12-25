"""Rational inputs for the common-bit array bounds."""

import csv
import sys
from fractions import Fraction as F
from itertools import groupby
from math import ceil
from subprocess import check_output

from carry_pressure import ROOT
from check_increments import read

BASE = 1 << 50
UNIT = 1 << 62


def parameters():
    choices = {
        (l, u) for n, g, i, w, l, u, r in read("quotient_orders") if n >= 9 and l > 2
    }
    for l, lo, hi in [
        (3, 598, 629),
        (5, 578, 601),
        (7, 566, 589),
        (9, 561, 570),
        (11, 555, 564),
        (14, 550, 557),
        (17, 545, 552),
    ]:
        choices.update((l, x * 10000) for x in range(lo, hi + 1, 2))
    return sorted((l, t, {3: 10, 5: 7, 7: 5}.get(l, 5)) for l, t in choices)


def generate(r, b, options):
    args = [r, b, len(options)]
    factors = []
    for l, u in options:
        p = F(u, 10**7)
        a, c = 2 * p, 2 - 2 * p
        h = ((a**r + c**r) / 2) ** b
        factors.append(h**l)
        vals = [ceil(BASE * a**w * c ** (b * r - w) / h) for w in range(r * b + 1)]
        assert max(vals) <= BASE << b
        args.extend([l, *vals])
    out = check_output(
        [ROOT / "build/history_arrays"], input=" ".join(map(str, args)), text=True
    )
    for num, fac in zip(map(int, out.split()), factors, strict=True):
        assert 0 < num <= UNIT << ((r - 1) * b)
        yield num, fac * num / (UNIT << ((r - 1) * b))


def rows():
    for (r, b), group in groupby(parameters(), lambda z: (min(9, z[0]), z[2])):
        items = [(l, t) for l, t, _ in group]
        for (l, t), (num, bound) in zip(
            items, generate(r, b, [(max(l, 9), t) for l, t in items]), strict=True
        ):
            yield l, t, b, num, ceil(bound * UNIT)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["order", "tilt_e7", "depth", "normalized_sum", "upper_e62"])
    for row in rows():
        writer.writerow(row)
        sys.stdout.flush()
