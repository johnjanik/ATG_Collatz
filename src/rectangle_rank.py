"""Rebuild the order-18 upper lists using the new bias on all high digits."""

import csv
import sys
from fractions import Fraction

from compatible_kernel import HEADER, rows
from seven_rank import seed

BIAS = 59805
OPTIONS = (18, BIAS, 20, 236, 7, 64, 26)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if sys.argv[1:] == ["seed"]:
        writer.writerow(["valuation", "numerator"])
        writer.writerows(enumerate(seed(t=Fraction(BIAS, 100000))))
    elif len(sys.argv) == 1:
        writer.writerow(HEADER)
        writer.writerows(rows(OPTIONS))
    else:
        raise SystemExit("usage: rectangle_rank.py [seed]")
