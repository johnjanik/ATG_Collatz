"""Upper rank lists for the order comparison. Reuse the exact seed kernels."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

from height_kernels import lists, total

# order, tilt, residue bits, bins per doubling
OPTIONS = ((17, F(".5998"), 7, 64), (18, F(".5975"), 7, 64), (19, F(".5942"), 6, 64))
START = 20
STOP = 124


def rows(option):
    order, t, bits, width = option
    for (depth, slope), runs in lists(t, START, STOP, bits, width):
        yield order, depth, slope, total(runs, order, depth)


def collect(option):
    return list(rows(option))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["order", "depth", "slope_power", "numerator"])
    with ProcessPoolExecutor(max_workers=2) as workers:
        for table in workers.map(collect, OPTIONS):
            writer.writerows(table)
            sys.stdout.flush()
