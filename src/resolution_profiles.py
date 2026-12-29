"""Evaluate the two limiting clock laws in the resolutions note.

These are analytic profile values. No component density is assumed or fitted.
"""
import csv
from math import log2, sqrt, pi, erfc, exp
import sys

ALPHA = log2(3)
C = 1/(1-ALPHA/2)
SIGMA = ALPHA*C**1.5/2
BETA = C-1
WIDTHS = (0.25, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5)

def cdf(x):
    return erfc(-x/sqrt(2))/2


def density(x):
    return exp(-x*x/2)/sqrt(2*pi)


def mass(D, displacement, bias=BETA):
    radius = D*sqrt(20)
    x = abs(displacement)+bias
    return cdf((radius-x)/SIGMA)-cdf((-radius-x)/SIGMA)


def permitted_radius(D, fraction, bias=BETA):
    if not (0 < fraction <= 1):
        raise ValueError("mass fraction outside (0,1]")
    if fraction >= mass(D, 0, bias):
        return 0.0
    low, high = 0.0, 1.0
    while mass(D, high, bias) > fraction:
        high *= 2
    for _ in range(70):
        mid = (high+low)/2
        if mass(D, mid, bias) > fraction:
            low = mid
        else:
            high = mid
    return (high+low)/2


def rows():
    for D in WIDTHS:
        a = D*sqrt(20)
        loss = (density((a-BETA)/SIGMA)-density((a+BETA)/SIGMA))/SIGMA
        peak = mass(D, 0)
        vals = [mass(D, 0, 0), peak, loss, permitted_radius(D, peak*0.9),
                permitted_radius(D, peak*0.99)]
        yield [D]+[f"{v:.12f}" for v in vals]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["D", "plain_peak", "minimum_peak", "right_loss", "radius90", "radius99"])
    writer.writerows(rows())
