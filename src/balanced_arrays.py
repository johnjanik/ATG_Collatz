"""Additional short array bounds, including even row sizes."""

import csv
import sys
from math import ceil

from history_arrays import UNIT, generate

TESTS = [
    (3, 11, [607, 609, 611, 613]),
    (4, 8, [592, 594, 596, 598, 600, 602]),
    (6, 6, [576, 578, 580, 582, 584]),
    (7, 6, [570, 572, 574, 576, 578, 580]),
    (8, 5, [567, 569, 571, 573]),
    (5, 8, [584, 586, 588, 590]),
]


def rows():
    for r, b, tilts in TESTS:
        options = [(9, u * 10000) for u in tilts]
        for (_, tau), (num, value) in zip(
            options, generate(r, b, options), strict=True
        ):
            yield r, tau, b, num, ceil(value * UNIT)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["order", "tilt_e7", "depth", "normalized_sum", "upper_e62"])
    for row in rows():
        writer.writerow(row)
        sys.stdout.flush()
