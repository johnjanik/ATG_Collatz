"""Seventh moment of the pair correlation, by shift valuation through depth 87."""

import csv
import sys

from compatible_kernel import HEADER, rows

OPTION = (7, 63080, 20, 87, 6, 64, 21)

if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows(OPTION))
