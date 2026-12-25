"""Integer lower bounds for the comparison with independent block labels.

These are bounds in the modified model only. They never count Collatz hits.
"""

import csv
import sys
from math import comb, floor

from check_shared import DU, PL, PU

WIDTHS = (128, 256, 512, 1024, 2048, 4096, 8192)


def bound(b):
    m = 2 * b * b
    # There are at most 19 cuts through h. Sacrifice a whole pair for each.
    good = b - 19
    f = floor((1 - DU) * b)
    hi = 73 * b // 100
    lo0 = floor(2 * b * PL) - hi
    lo1 = floor(2 * b * PU) + 1 - hi
    assert b > 19 and hi > PU * b and 0 < lo0 <= lo1 < b

    # For each nonexceptional block at least binomial(b,w)/b rotations
    # (counted as distinct strings) meet the line from start to end.
    def bits(w):
        return (comb(b, w) // b).bit_length() - 1

    high = b * f + good * bits(hi)
    low = b * f + good * min(bits(lo0), bits(lo1))
    loss = (6 + 2 * m).bit_length()
    rate = high + 9 * low - 8 * b * (b + 1) - m - loss
    return b, m, good, f, hi, lo0, lo1, high, low, rate, 10**6 * rate // m


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        [
            "width",
            "length",
            "good_pairs",
            "degrees",
            "high_ones",
            "low_min",
            "low_max",
            "log_high_lb",
            "log_low_lb",
            "excess_lb",
            "rate_e6_lb",
        ]
    )
    w.writerows(bound(b) for b in WIDTHS)
