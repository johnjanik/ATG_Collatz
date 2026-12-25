"""Regenerate the complete array bounds for the height-dependent cuts."""

import csv
import sys
from fractions import Fraction as F

from carry_pressure import array_bound
from check_increments import read


def parameters():
    return sorted({(l, t, b) for *_, l, t, b in read("height_orders") if l != 2})


def rows():
    # Order two reuses the certified depth-64 recurrence from height_kernels.
    for l, t, b in parameters():
        q = array_bound(b, F(t, 10**7), l)
        yield l, t, b, q.numerator, q.denominator


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["order", "tilt_e7", "depth", "upper_numerator", "denominator"])
    out.writerows(rows())
