"""Exact short arrivals near powers of three. Generate compact witnesses.

Inputs are represented as (t,i,j,ell,e) so the 60,000-bit integers need
not be serialized. All bounds below are integer comparisons.
"""
import csv
import sys

T = 60000
GRID = 21*T
EXTRA = 40
ANCHOR = 2**T-5
COLUMNS = ["t", "grid", "i", "s", "j", "ell", "offset", "inverse_odd",
           "divisions", "odd", "target_ppm", "start_low_ppm", "start_high_ppm"]


def power_below(x):
    """Return the exponent and value of the greatest power of three <= x."""
    lo, hi = 0, x.bit_length()
    while hi-lo > 1:
        mid = (lo+hi)//2
        if 3**mid <= x:
            lo = mid
        else:
            hi = mid
    return lo, 3**lo


def target_range():
    # Scan every i between 0.27t and 0.32t. The update is exact since
    # the current value plus five is still divisible by eight.
    lo, hi = 27*T//100, 32*T//100
    y = (9**lo << (T-3*lo))-5
    j, power = power_below(y)
    for i in range(lo, hi+1):
        if y >= 3*power:
            j += 1
            power *= 3
        assert power <= y < 3*power
        if 512*y <= 513*power:
            assert 3*(i+EXTRA) <= T
            assert (9**(i+EXTRA) << (T-3*(i+EXTRA)))-5 > 40*y
            assert 2**GRID <= (16*y)**21 and (16*y)**19 <= 2**GRID
            yield i, j, y, power
        assert (y+5) % 8 == 0
        y = 9*((y+5)//8)-5


def offsets(jmin, jmax):
    # Scan all possible ell in this finite range. A candidate offset
    # exists only for the first power of two above 3^ell.
    power = 3**jmax
    for ell in range(jmax+1, jmax+T//80+1):
        power *= 3
        a = power.bit_length()
        e = a+3-T
        if (e >= 7*(ell-jmin) and 400*2**a >= 401*power
                and 1000*2**a <= 1007*power):
            yield ell, e, power


def rows():
    targets = list(target_range())
    keys = list(offsets(targets[0][1], targets[-1][1]))
    for i, j, y, power in targets:
        for ell, e, _ in keys:
            d = ell-j
            assert 1 <= d and e >= 7*d
            # All a >= 2. Hence the subtraction from the anchor in
            # the normalized inverse formula is < sum (3/4)^i / 3 = 1.
            low = (ANCHOR-1) << e
            high = ANCHOR << e
            den = 8*y*3**d
            assert den < low < high and 128*high < 129*den
            assert e+3*i < GRID
            yield (T, GRID, i, 3*i, j, ell, e, d, e+3*i, d+2*i,
                   10**6*(y-power)//power, 10**6*(low-den)//den,
                   (10**6*(high-den)+den-1)//den)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(COLUMNS)
    writer.writerows(rows())
