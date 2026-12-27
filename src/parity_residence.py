"""Search parameters for the parity feedback bounds. The verifier uses rationals."""

import csv
from math import ceil, floor, log, log2
import sys

# c in eighths, kappa in thousandths. Include two large slopes for the tail tests.
SLOPES = {32: 515, 33: 513, 34: 511, 35: 510, 36: 509, 38: 507, 40: 505,
          44: 503, 48: 502, 56: 501, 64: 501, 80: 501}
SIZES = (10, 40, 100, 150, 200, 250, 300, 350, 375, 400, 410, 415, 417,
         450, 500, 525, 550, 555)
HEADER = ("height", "f", "windows", "c_eighths", "kappa_milli", "intercept_ppb",
          "tilt_ppm", "multiplier_ppb", "list_milli", "collision_milli")


def intercept(c):
    if c <= 1/log(2):
        return 1-c/2
    lo, hi = 0, .5
    for _ in range(60):
        x = (lo+hi)/2
        if log2((1-x)/x) > 2*c*(1-2*x):
            lo = x
        else:
            hi = x
    return -x*log2(x)-(1-x)*log2(1-x)-2*c*x*(1-x)


def coefficient(c, kappa):
    p = 1/log2(3)
    k = -.5*log2(4*p*(1-p))

    def score(i):
        u = i/10**6
        b = -log2(p+(1-p)*u)
        a = k + (log2(2*u/(1+u))-b)/2
        return min(2*a/c, b/kappa)

    lo, hi = 970000, 1000000
    while hi-lo > 3:
        mid = (lo+hi)//2
        if score(mid+1) > score(mid):
            lo = mid
        else:
            hi = mid+1
    j = max(range(lo, hi+1), key=score)
    return j, floor(10**9*score(j))-1


def rows():
    candidates = []
    for code, k in SLOPES.items():
        c = code/8
        u, multiplier = coefficient(c, k/1000)
        candidates.append((code, k, ceil(10**9*intercept(c))+2, u, multiplier))
    n = 949950
    for height in (520, 0):
        for f in SIZES + (() if height else (600, 648, 650, 658, 700, 750, 790, 795)):
            windows = n*100//(100*(height+f+2)+1)
            def rates(candidate):
                _, _, z, _, mult = candidate
                coef = mult*1e-9
                g = 1+coef*windows
                margin = 40.7795*g-(84.3705+f+2+coef*n*z*1e-9)
                return tuple(floor(1000*(margin-.025)/d) for d in (g,g+1))
            choice = max(candidates, key=rates)
            beta, delta = rates(choice)
            if delta > 0:
                yield height, f, windows, *choice, beta, delta


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
