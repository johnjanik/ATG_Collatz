"""Terminal residue and shared-face lower bounds on the genuine length-52 graph."""

import csv
from collections import Counter
from fractions import Fraction as F
import sys

from divisor_lists import G, UNIT, core, graph, histogram

HEADER = ("prefix", "ternary_digits", "degree", "near", "same_residue", "disjoint",
          "intersection_ppm", "same_face_ppm")


def rows():
    _, edges = graph()
    for u, mates in sorted(edges.items()):
        n = len(mates)
        weights = [v.bit_count() for _, v in mates]
        pairs = [(i, j, abs(a-b)*UNIT, (v & w).bit_count())
                 for i, (a, v) in enumerate(mates) for j, (b, w) in enumerate(mates)]
        # For the diagnostic only, condition both partners on the same face.
        # The first law always samples a partner uniformly, then one of its faces.
        active = [(mult, [i for i in range(n) if mask >> i & 1])
                  for mask, mult in histogram(mates).items()]
        for digits in range(16, 32):
            step = 3**digits
            near = sum(core(g) < G//step for _, _, g, _ in pairs)
            congruent = [(i, j, k) for i, j, g, k in pairs if g % step == 0]
            shared = sum(F(k, max(weights[i], weights[j])) for i, j, k in congruent)
            together = 0
            for mult, group in active:
                block = Counter()
                for i in group:
                    block[mates[i][0]*UNIT % step] += F(1, weights[i])
                together += mult * sum(v*v for v in block.values()) / sum(block.values())
            yield (u, digits, n, near, len(congruent), sum(k == 0 for _, _, k in congruent),
                   round(10**6*shared/n**2), round(10**6*together/n))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
