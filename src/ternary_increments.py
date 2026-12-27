"""Decompose the next ternary disagreement among still-equal partner pairs."""

import csv
from fractions import Fraction as F
from itertools import combinations, product
import sys

from divisor_lists import ENDS, UNIT, compatible, layers, masks

HEADER = ("digit", "prefix_hits", "carry_only", "odd_only", "both_cancel",
          "both_reinforce", "mass_ppb", "carry_only_ppb", "odd_only_ppb",
          "both_cancel_ppb", "both_reinforce_ppb", "failure_ppb")


def stream(x, y, signed_gap):
    """The first 16 rightmost odd ranks coincide. Continue from carry zero."""
    def odd_positions(t):
        word = t + (ENDS[0] << 13)
        return [j+11 for j in range(19, -1, -1) if (word >> j) & 1][3:]
    sign = 1 if signed_gap > 0 else -1
    lift = 0
    value = 2**56*abs(signed_gap)//UNIT
    for a, b in zip(odd_positions(x), odd_positions(y)):
        diff = sign*((1 << b)-(1 << a))
        symbol = (diff+lift) % 3
        assert symbol == value % 3
        yield lift % 3, diff % 3
        lift = (diff+lift-symbol)//3
        value //= 3
    # The six last shared odd ranks for this test contribute zero.
    for _ in range(6):
        assert lift % 3 == value % 3
        yield lift % 3, 0
        lift //= 3
        value //= 3


def rows():
    lines = layers()
    tables = masks(lines)
    seq = {k: [] for k in lines}
    for a, b in combinations(lines, 2):
        if tables[a] & tables[b] and compatible(lines[a], lines[b]):
            g = (lines[b][0]-lines[a][0])*3**13
            seq[a].append(list(stream(a, b, g)))
            seq[b].append(list(stream(b, a, -g)))
    total = sum(map(len, seq.values()))
    assert total == 1014
    counts = [[0]*5 for _ in range(15)]
    mass = [[F(0)]*5 for _ in range(15)]
    for alternatives in seq.values():
        for first, second in product(alternatives, repeat=2):
            for j, ((c, p), (d, q)) in enumerate(zip(first, second)):
                counts[j][0] += 1
                unit = F(1, total*len(alternatives))
                mass[j][0] += unit
                if c == d and p == q:
                    continue
                fail = (c+p-d-q) % 3
                kind = 1 if p == q else 2 if c == d else 4 if fail else 3
                counts[j][kind] += 1
                mass[j][kind] += unit
                if fail:
                    break
    for j, (cnt, m) in enumerate(zip(counts, mass), 16):
        delta = (m[1]+m[2]+m[4])/m[0]
        yield j, *cnt, *(round(v*10**9) for v in (*m, delta))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
