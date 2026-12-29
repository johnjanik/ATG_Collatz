"""Exact Haar measure of the union of the two-sided parity tests.

Each length h past word with a ones defines a ternary cylinder of depth a.
Partition the ternary side by all these cylinders, counting multiple words
in a cylinder only once. Within a cell count forward words by a barrier DP.
"""
import csv
from math import comb
import sys


def thresholds(H):
    # Compare integer powers, including the allowance of 0.4 bits.
    sides = [min([a for a in range(h+1)
                  if 3**(1000*a) >= 2**(1010*h+3*H)]+[H+1])
             for h in range(H+1)]
    total = next(a for a in range(H+1) if 3**(50*a) >= 2**(51*H-20))
    return sides, total


def levels(H, sides):
    # Extending a past word at the right updates the numerator
    # 2^h y = 3^a x + B. Modulo 3^a the y-residue is B/2^h.
    labels = {}
    def extend(h, a, B):
        if h >= 1 and a >= sides[h]:
            residue = B*pow(2**h, -1, 3**a) % 3**a
            labels.setdefault((a, residue), set()).add(h)
        if h < H-1:
            extend(h+1, a, B)
            extend(h+1, a+1, 3*B+(1 << h))
    extend(0, 0, 0)
    return labels


def cuts(H):
    sides, minimum = thresholds(H)
    labels = levels(H, sides)
    # Descend only through nodes having an active descendant.
    branch = set()
    for a, residue in labels:
        for d in range(a):
            branch.add((d, residue % 3**d))
    # Each cut asks for at least threshold[l] ones in the first l
    # future bits. Larger past weight at the same h dominates.
    frequencies = {}
    def visit(a, residue, threshold):
        for h in labels.get((a, residue), ()):
            length = H-h
            threshold[length] = max(sides[length], minimum-a)
        if (a, residue) in branch:
            for digit in range(3):
                visit(a+1, residue+digit*3**a, threshold.copy())
        else:
            key = tuple(threshold)
            frequencies[key] = frequencies.get(key, 0)+3**(H-a)
    visit(0, 0, [H+1]*H)
    assert sum(frequencies.values()) == 3**H
    union = marginal = 0
    for limits, weight in frequencies.items():
        alive = [1]
        for length in range(1, H):
            alive = [x+y for x, y in zip(alive+[0], [0]+alive)]
            bound = limits[length]
            if bound <= length:
                marginal += weight*2**(H-length)*sum(
                    comb(length, i) for i in range(bound, length+1))
                alive[bound:] = [0]*(length+1-bound)
        union += weight*(2**H-2*sum(alive))
    # Count words instead of residues and sum over all cuts for comparison.
    word_bound = 0
    for h in range(1, H):
        l = H-h
        for a in range(sides[h], h+1):
            for b in range(max(sides[l], minimum-a), l+1):
                word_bound += comb(h, a)*comb(l, b)*2**h*3**(H-a)
    assert 0 <= union <= marginal <= word_bound
    return H, union, marginal, word_bound, 6**H


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["length", "any_cut", "cut_sum", "word_sum", "modulus"])
    for H in range(2, 19):
        out.writerow(cuts(H))
