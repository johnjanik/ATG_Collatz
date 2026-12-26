"""Averaging exact seven-word completions over a scalar Collatz history."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, perm

from compatible_middle import constant
from terminal_cores import minimum

# Piece length, common weights, first minimum times, test depths.
CASES = (
    (5, (4, 4, 4, 1), (0, 0, 0, 5), (3, 4)),
    (7, (5, 6, 3), (0, 0, 7), (6, 7)),
    (8, (6, 6, 4), (0, 0, 8), (9, 10)),
    (5, (4, 4, 2, 4, 2), (0, 0, 5, 0, 5), (6,)),
)
HEADER = (
    "m",
    "piece",
    "depth",
    "cap",
    "words",
    "bins",
    "peak",
    "nines",
    "capped",
    "small_bin",
    "tree",
    "tree_above",
    "all_edges",
    "best_star",
    "total_removed",
    "removed_above",
    "rounds",
    "left",
    "peak_load_num",
    "peak_load_den",
    "mixed_first",
    "mixed_removed",
    "mixed_above",
    "mixed_rounds",
    "mixed_left",
)
CAPS = tuple(range(9, 15))
EDGES = tuple(combinations(range(9), 2))


def setup(length, weights, minima):
    lists = []
    for v, low in zip(weights, minima, strict=True):
        lists.append(
            [
                x
                for x in range(1 << length)
                if x.bit_count() == v and minimum(x, length) == low
            ]
        )
    words = {}
    for choices in product(*lists):
        w = sum(x << (i * length) for i, x in enumerate(choices))
        assert all(
            3 ** (w % (1 << i)).bit_count() >= 1 << i
            for i in range(1, length * len(weights) + 1)
        )
        words[w] = tuple(constant(x) for x in choices)
    return words


def bins_for(words, m, k, h):
    d = 3**k
    v = (d + k * d // (3 << m)) >> h
    g = 1
    while g * 3 <= 2 * v + 1:
        g *= 3
    inv = pow(1 << (m + h), -1, d)
    bins = defaultdict(list)
    for w in words:
        bins[((constant(w) * inv) % d) // g].append(w)
    return bins


def incidence(words, bins):
    lists = list(map(set, zip(*words.values())))
    pairs = [Counter(y - x for x in links for y in links) for links in lists]
    lookup = {}
    den = []
    records = []
    parents = []
    refined = []
    for group in bins.values():
        if len(group) < 9:
            continue
        ids = {}
        points = {}
        for u, v in combinations(sorted(group), 2):
            gap = tuple(y - x for x, y in zip(words[u], words[v]))
            gap = max(gap, tuple(-z for z in gap))
            if gap not in lookup:
                lookup[gap] = len(den)
                size = 1
                for p, z in zip(pairs, gap):
                    size *= p[z]
                den.append(size)
            ids[u, v] = lookup[gap]
            points[u, v] = len(parents)
            parents.append(lookup[gap])
        for nine in combinations(sorted(group), 9):
            records.append((len(group), tuple(ids[nine[i], nine[j]] for i, j in EDGES)))
            refined.append(
                (len(group), tuple(points[nine[i], nine[j]] for i, j in EDGES))
            )
    return records, den, refined, parents


def loads(records, den):
    # Every unordered pair occurrence contributes 7! placements at one fixed
    # oriented edge and fixed sign. Reversing that sign gives the same count.
    counts = Counter(h for _, edges in records for h in edges)
    return [Fraction(factorial(7) * counts[i], size) for i, size in enumerate(den)]


def ranking(weights):
    return {
        i: r for r, i in enumerate(sorted(range(len(weights)), key=weights.__getitem__))
    }


def test(edges, weights, rank, compare=False):
    # Kruskal's algorithm minimizes the sum of log loads. Keep exact products.
    order = sorted(enumerate(edges), key=lambda x: rank[x[1]])
    parents = list(range(9))
    tree = Fraction(1)
    left = 8
    for edge, h in order:
        i, j = EDGES[edge]
        a, b = parents[i], parents[j]
        if a != b:
            tree *= weights[h]
            parents = [a if t == b else t for t in parents]
            left -= 1
            if not left:
                break
    if not compare:
        return tree
    stars = [Fraction(1)] * 9
    for (i, j), h in zip(EDGES, edges, strict=True):
        stars[i] *= weights[h]
        stars[j] *= weights[h]
    assert tree <= min(stars)
    return tree, weights[order[-1][1]] ** 8, min(stars)


def mixed_pass(records, parents, den, limit, cap):
    """Each actual pair chooses its own degree or its history average."""
    active = records
    rounds = first = 0
    while active:
        counts = Counter(i for _, edges in active for i in edges)
        sums = Counter()
        for i, n in counts.items():
            sums[parents[i]] += n
        total = [Fraction(factorial(7) * sums[h], size) for h, size in enumerate(den)]
        prices = [
            min(total[h], Fraction(factorial(7) * counts[i]))
            for i, h in enumerate(parents)
        ]
        rank = ranking(prices)
        keep = [row for row in active if test(row[1], prices, rank) > limit]
        if len(keep) == len(active):
            break
        if not rounds:
            first = len(active) - len(keep)
        rounds += 1
        active = keep
    removed = len(records) - len(active)
    above = sum(b > cap for b, _ in records) - sum(b > cap for b, _ in active)
    return first, removed, above, rounds, len(active)


def rows():
    for length, weights, minima, depths in CASES:
        m, k = length * len(weights), sum(weights)
        words = setup(length, weights, minima)
        for h in depths:
            bins = bins_for(words, m, k, h)
            records, den, refined, parents = incidence(words, bins)
            values = loads(records, den)
            peak = max(values)
            ranks = ranking(values)
            passes = [test(edges, values, ranks, True) for _, edges in records]
            for cap in CAPS:
                lim = perm(cap - 2, 7) ** 8
                active = [
                    r for r, (tr, _, _) in zip(records, passes, strict=True) if tr > lim
                ]
                first = len(records) - len(active)
                rounds = int(first > 0)
                while active and rounds:
                    values = loads(active, den)
                    ranks = ranking(values)
                    keep = [r for r in active if test(r[1], values, ranks) > lim]
                    if len(keep) == len(active):
                        break
                    active = keep
                    rounds += 1
                mixed = mixed_pass(refined, parents, den, lim, cap)
                assert mixed[0] >= first and mixed[-1] <= len(active)
                yield (
                    m,
                    length,
                    h,
                    cap,
                    len(words),
                    len(bins),
                    max(map(len, bins.values())),
                    len(records),
                    sum(comb(min(cap, len(g)), 9) for g in bins.values()),
                    sum(size <= cap for size, _ in records),
                    first,
                    sum(
                        size > cap and tr <= lim
                        for (size, _), (tr, _, _) in zip(records, passes, strict=True)
                    ),
                    sum(mx <= lim for _, mx, _ in passes),
                    sum(star <= lim for _, _, star in passes),
                    len(records) - len(active),
                    sum(size > cap for size, _ in records)
                    - sum(size > cap for size, _ in active),
                    rounds,
                    len(active),
                    peak.numerator,
                    peak.denominator,
                    *mixed,
                )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(rows())
