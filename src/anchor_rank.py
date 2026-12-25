"""Extend the order-18 upper sums with seven valuation classes and a tail."""

import csv
import sys

from compatible_kernel import HEADER, rows

OPTION = (18, 59750, 20, 208, 7, 64, 131)

if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(rows(OPTION))
