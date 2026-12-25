"""Find new block schedules using the extended list of short arrays."""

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
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["critical", "blocks", "gamma_e8", "i", "mix_e8", "order", "tilt_e7", "depth"]
    )
    writer.writerows(schedules(extra))
