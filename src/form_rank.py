"""Order-18 kernel with a lower bound on the cumulative rounding excess."""

import csv
import sys

from compatible_kernel import HEADER, rows

OPTIONS = (18, 59805, 20, 257, 7, 32, 26)

if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for row in rows(OPTIONS, credit=True):
        out.writerow(row)
        sys.stdout.flush()
