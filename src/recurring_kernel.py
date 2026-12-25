"""Depth-69 upper numerators for the two pair correlations used in the test."""

import csv
import sys

from compatible_kernel import HEADER, rows

OPTIONS = [(6, t, 20, 69, 6, 64, 21) for t in (63080, 63150)]

if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for option in OPTIONS:
        out.writerows(rows(option))
        sys.stdout.flush()
