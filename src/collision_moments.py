"""Valuation sums for binary two-point moments used in the collision bounds."""

import csv
import sys
from fractions import Fraction

from compatible_kernel import HEADER, group_totals
from height_kernels import lists

BIAS = 63088
DEPTH = 162
BITS = 6
WIDTH = 32
FIRST = 24


def rows():
    for (r, slope), ranks in lists(
        Fraction(BIAS, 10**5), 20, DEPTH, BITS, WIDTH, first=FIRST, credit=True
    ):
        assert slope == 0
        for q in (2, 3, 4, 6):
            for val, num in group_totals(ranks, q, r, BITS):
                yield q, BIAS, 20, DEPTH, BITS, WIDTH, FIRST, r, val, num


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for row in rows():
        out.writerow(row)
        sys.stdout.flush()
