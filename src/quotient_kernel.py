"""Longer renewal certificate for the rank estimate after folding endpoints."""

import csv
import sys
from fractions import Fraction as F

from height_kernels import lists, total

START = 20
STOP = 122
BITS = 5
WIDTH = 32
ORDER = 17
TAU = F(".5997")


def rows():
    for (depth, slope), runs in lists(TAU, START, STOP, BITS, WIDTH):
        yield depth, slope, total(runs, ORDER, depth)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["depth", "slope_power", "numerator"])
    writer.writerows(rows())
