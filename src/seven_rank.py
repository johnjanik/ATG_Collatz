"""Rebuild the first stages of the order-18 estimate with separate valuation classes."""

import csv
import sys
from fractions import Fraction as F

from carry_pressure import SCALE, pairs
from compatible_kernel import HEADER, rows

OPTION = (18, 59750, 20, 124, 7, 64, 26)


def seed(n=19, q=18, t=F(".5975")):
    c = pairs(n, t)
    half = 2 ** (n - 1)
    error = (2 * SCALE + 1) * 2 * half
    for i in range(n):
        group = range(2**i if i < n - 1 else 0, half, 2 ** (i + 1))
        mean = sorted(c[k] + c[half - k] for k in group)
        contrast = sorted(abs(c[k] - c[half - k]) + error for k in group)
        yield sum(
            (u + v) ** q + (u - v) ** q - 2 * u**q
            for u, v in zip(mean, contrast, strict=True)
        )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    if sys.argv[1:] == ["seed"]:
        out.writerow(["valuation", "numerator"])
        out.writerows(enumerate(seed()))
    elif len(sys.argv) == 1:
        out.writerow(HEADER)
        out.writerows(rows(OPTION))
    else:
        raise SystemExit("usage: seven_rank.py [seed]")
