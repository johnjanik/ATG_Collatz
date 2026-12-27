"""Select witnesses for the list and collision rates, checked with rationals."""

import csv
import sys
from math import floor, log2

LENGTH = 949940
SCALE = 10**6
SIZES = (10, 40, 100, 150, 200, 250, 300, 350, 375, 400, 410, 415, 417)
HEADER = (
    "height", "length_plus_step", "windows", "list_milli", "list_x_ppt",
    "collision_milli", "collision_x_ppt",
)


def entropy(x):
    return -x*log2(x)-(1-x)*log2(1-x)


def choose(size, runs, collision):
    # Beta and delta are rounded down to thousandths of M. A strictly
    # positive safety margin leaves room for the rational log certificates.
    def test(rate):
        t = 40.7795-rate
        lo, hi = 0, .5
        for _ in range(50):
            x = (lo+hi)/2
            if LENGTH*entropy(x) < runs*t:
                lo = x
            else:
                hi = x
        witness = floor(lo*10**12)-1
        x = witness/10**12
        v = 2*LENGTH*x*(1-x)/SCALE
        p = 1/log2(3)
        psi = SCALE*(entropy(p)-v-(1-v)*entropy((p-v/2)/(1-v)))
        deficit = psi+t-size-2
        return deficit > 84.3705 + (rate if collision else 0) + .02, witness

    lo, hi = 0, 40779
    assert test(lo)[0]
    while lo+1 < hi:
        mid = (lo+hi)//2
        if test(mid/1000)[0]:
            lo = mid
        else:
            hi = mid
    return lo, test(lo/1000)[1]


def rows():
    for height in (520, 0):
        for size in SIZES + ((500, 600, 648, 650, 658) if height == 0 else ()):
            runs = (100*LENGTH)//(100*(height+size+2)+2)
            yield (height, size, runs, *choose(size, runs, False), *choose(size, runs, True))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
