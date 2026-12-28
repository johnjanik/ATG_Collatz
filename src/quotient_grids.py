"""Integer three-point correlations and counts for common terminal quotients."""

import csv
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement
from math import ceil, floor
import sys

from check_shared import PL, logs

# n new triples, omitted shared words, block length, front and tail tilts in 1/1000.
CASES = (
    (2, 0, 8, 241, 231),
    (11, 0, 8, 176, 173),
    (12, 0, 8, 172, 168),
    (17, 6, 8, 154, 151),
    (18, 6, 1, 142, 138),
    (18, 6, 3, 147, 143),
    (18, 6, 4, 147, 145),
    (18, 6, 5, 149, 145),
    (18, 6, 8, 151, 148),
    (19, 6, 8, 149, 146),
)
HEADER = ("partners", "omitted", "bits", "tail", "tilt_1000", "log_rate_1e9",
          "array_cost_upper", "frequency_lower", "keys_lower")

# Parameters in units M. Take slack on the base size to discard small bases.
JLO, JHI = F('50044.46'), F('50044.48')
HLO = 10**6-JHI
BASE, BAND, CAP = F('40.77'), F('40.77'), F('125.15')


def input_weights(bits):
    out = []
    for value in range(1 << bits):
        total = 0
        for _ in range(bits):
            bit = value % 2
            total += bit
            value = (value + (2*value+1)*bit)//2
        out.append(total)
    return out


@cache
def triples(bits):
    """Compress (0,s,t) by translation and permutation, preserving multiplicity."""
    weights = input_weights(bits)
    n = len(weights)
    counts = {}
    for i, j in combinations_with_replacement(range(n), 2):
        key = min((i, j), (j-i, (n-i) % n), ((n-j) % n, (i-j) % n))
        counts[key] = counts.get(key, 0)+(1 if i == j else 2)
    assert sum(counts.values()) == n*n
    result = []
    for (i, j), multiplicity in counts.items():
        h = [0]*(3*bits+1)
        for k in range(n):
            h[weights[k]+weights[(k+i) % n]+weights[(k+j) % n]] += 1
        result.append((multiplicity, h))
    return result


def moment(bits, tilt, columns):
    n = 1 << bits
    powers = [(1000+tilt)**k*(1000-tilt)**(3*bits-k) for k in range(3*bits+1)]
    numerator = sum(c*sum(a*b for a, b in zip(h, powers))**columns
                    for c, h in triples(bits))
    return F(numerator, n*n*(n*1000**(3*bits))**columns)


def rate_row(n, omit, bits, tail, tilt):
    """Outward rounding for the two cut estimates and two types of bin count."""
    rate = ceil(logs(moment(bits, tilt, n+1))[1]*10**9/bits)
    r = F(rate, 10**9)
    pos, neg = logs(1+F(tilt, 1000)), logs(1-F(tilt, 1000))
    gain = PL*pos[0]+(1-PL)*neg[0]
    literal = 9+3*n-omit
    active = 3*(n+1)
    fixed = 6-omit
    # J / M in [JLO,JHI], d <= 1 - JLO/10^6, a_0 < 1.439.
    cost = (fixed*(1-JLO/10**6)+n+3+r)*JHI + 4*n + 2*active*pos[1] - active*gain*JLO
    coeff = fixed*F('1.439')+n+3+r+2*n-active*neg[0]
    budget = HLO+724+BAND+(n-1)*BASE-6-omit*CAP
    if tail:
        # Earlier lifts cost (literal-1)(520-e), before maximizing in e.
        assert coeff > literal-1
        cost += coeff*520
    fixed_keys = budget-cost-420600-(0 if tail else (literal-1)*520)
    return (n, omit, bits, tail, tilt, rate, ceil(cost), floor(budget-cost),
            floor(fixed_keys) if not omit else '')


def rates():
    for n, omit, bits, front, back in CASES:
        for tail, tilt in enumerate((front, back)):
            yield rate_row(n, omit, bits, tail, tilt)


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HEADER)
    writer.writerows(rates())
