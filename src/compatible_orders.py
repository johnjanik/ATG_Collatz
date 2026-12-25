"""Optional numerical search with the depth-87 correlation certificate."""

import csv
import sys
from math import log2

from check_increments import read
from history_arrays import UNIT
from history_orders import schedules

if __name__ == "__main__":
    extra = [
        (order, u, r, log2(b / UNIT) / r)
        for order, u, r, _, b in read("balanced_arrays")
    ]
    extra.append((2, 6315000, 87, 0.00172186))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["critical", "blocks", "gamma_e8", "i", "mix_e8", "order", "tilt_e7", "depth"]
    )
    writer.writerows(schedules(extra))
