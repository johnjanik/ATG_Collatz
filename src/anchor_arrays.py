"""Cyclic arrays to bound the moment with an anchor and eight partners."""

import csv
import sys
from math import ceil

from history_arrays import UNIT, generate

TESTS = [
    (3, 12, [(9, x) for x in [607, 609, 611, 613]]),
    (4, 9, [(9, x) for x in [594, 596, 598, 600]]),
    (5, 9, [(9, x) for x in [584, 586, 588, 590]]),
]


def rows():
    for r, b, options in TESTS:
        tests = [(l, t * 10000) for l, t in options]
        for (_, t), (num, value) in zip(tests, generate(r, b, tests), strict=True):
            yield r, t, b, num, ceil(value * UNIT)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["order", "tilt_e7", "depth", "normalized_sum", "upper_e62"])
    for row in rows():
        writer.writerow(row)
        sys.stdout.flush()
