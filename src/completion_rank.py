"""Continue the order-18 certificate from depth 208 at the same tilt."""

import csv
import sys

from compatible_kernel import HEADER, rows

OPTION = (18, 59750, 20, 236, 7, 64, 131)

if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(rows(OPTION))
