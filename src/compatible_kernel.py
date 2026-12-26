"""Upper sums for staged, zero-slope kernels, grouped by shift valuation."""

import csv
import sys
from fractions import Fraction as F

from height_kernels import lists, total

OPTIONS = [
    # moment, tilt in units of 1e-5, seed, terminal depth, residue bits, bins, first depth
    (9, 63150, 20, 165, 6, 64, 21),
    (18, 59750, 20, 190, 6, 64, 130),
]
HEADER = [
    "order",
    "tau_e5",
    "seed",
    "depth",
    "bits",
    "width",
    "first",
    "r",
    "valuation",
    "numerator",
]


def group_totals(runs, q, stop, bits):
    groups = [[] for _ in range(bits + 1)]
    for row in runs:
        h = row[2]
        val = (h & -h).bit_length() - 1 if h else bits
        groups[val].append(row)
    for val, subset in enumerate(groups):
        # Pool the valuations >= bits. Each remaining group has exactly
        # 2^(stop - 1 - val - 1) entries, counting multiplicities.
        yield val, total(subset, q, stop - min(val + 1, bits))


def rows(option, *, credit=False):
    q, t, seed, depth, bits, width, first = option
    for (r, slope), runs in lists(
        F(t, 10**5), seed, depth, bits, width, first=first, credit=credit
    ):
        assert slope == 0
        for val, num in group_totals(runs, q, r, bits):
            yield [*option, r, val, num]


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for option in OPTIONS:
        if len(sys.argv) == 1 or option[0] == int(sys.argv[1]):
            out.writerows(rows(option))
            sys.stdout.flush()
