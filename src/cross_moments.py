"""Integer upper lists used for the scalar tests and binary fourth sum."""

import csv
import sys
from fractions import Fraction

from compatible_kernel import HEADER, group_totals
from height_kernels import lists

# Bias (units of 10^-5), terminal depth, residue bits, width, first depth, orders
CASES = ((63038, 202, 8, 32, 26, (7, 8, 9, 10)), (61572, 96, 6, 8, 24, (2,)))


def rows():
    for t, depth, bits, width, first, orders in CASES:
        for (r, slope), runs in lists(
            Fraction(t, 10**5), 20, depth, bits, width, first=first, credit=True
        ):
            assert slope == 0
            for q in orders:
                for val, n in group_totals(runs, q, r, bits):
                    yield q, t, 20, depth, bits, width, first, r, val, n


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for row in rows():
        out.writerow(row)
        sys.stdout.flush()
