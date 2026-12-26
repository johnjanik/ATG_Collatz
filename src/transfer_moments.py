"""Simultaneous order-seven and order-nine upper sums at bias 0.63020."""

import csv
import sys
from fractions import Fraction

from compatible_kernel import HEADER, group_totals
from height_kernels import lists

PARAMETERS = (63020, 20, 111, 8, 64, 23)


def rows():
    tilt, seed, depth, bits, width, first = PARAMETERS
    for (r, slope), runs in lists(
        Fraction(tilt, 10**5), seed, depth, bits, width, first=first
    ):
        assert slope == 0
        for q in (7, 9):
            for val, n in group_totals(runs, q, r, bits):
                yield (q, *PARAMETERS, r, val, n)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
