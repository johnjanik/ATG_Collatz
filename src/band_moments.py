"""Projection moment certificates on a common set of upper lists."""

import csv
import sys
from fractions import Fraction

from compatible_kernel import HEADER, group_totals
from height_kernels import lists

PARAMETERS = (63050, 20, 154, 8, 16, 26)


def rows():
    tilt, seed, depth, bits, width, first = PARAMETERS
    for (r, slope), runs in lists(
        Fraction(tilt, 10**5), seed, depth, bits, width, first=first, credit=True
    ):
        assert slope == 0
        for q in (7, 8, 9, 10):
            for val, n in group_totals(runs, q, r, bits):
                yield (q, *PARAMETERS, r, val, n)


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for row in rows():
        out.writerow(row)
        sys.stdout.flush()
