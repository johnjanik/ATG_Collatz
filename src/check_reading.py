"""Test the higher-energy count on the reduced-depth example of Anchor probabilities."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial, perm

from check_shared import DL
from compatible_middle import constant
from recurring_scores import BINS, H, K, M
from scattered_bins import groups


def smooth_part(t):
    """Return the largest divisor of |t| supported on the primes 2 and 3."""
    v = abs(t)
    assert v
    for prime in (2, 3):
        while v % prime == 0:
            v //= prime
    return abs(t) // v


def check():
    # One integer link per word, with the very same grouping as the chart.
    *_, g, _, families = groups(M, K, H)
    table = defaultdict(dict)
    for word, y in families[5, 0].items():
        z, nu = divmod(y, g)
        assert nu not in table[z]
        table[z][nu] = constant(word)
    bins = {z: set(a.values()) for z, a in table.items() if len(a) >= 17}
    assert len(bins) == 32 and all(len(bins[z]) == len(table[z]) for z in bins)
    sizes, rich = Counter(), {}
    for z, w in permutations(bins, 2):
        shifts = Counter(b - a for a in bins[z] for b in bins[w])
        sizes.update(shifts.values())
        for t, r in shifts.items():
            if r >= 9:
                assert smooth_part(t) ** 20 >= 2 ** (9 * M)
                rich[z, w, t] = r
    assert {r: n for r, n in sizes.items() if r >= 9} == {9: 14, 12: 6}
    assert {(z, w) for (z, w, t), r in rich.items() if r == 12} == set(
        permutations(BINS, 2)
    )
    assert sorted({abs(t) for (z, w, t), r in rich.items() if r == 12}) == [
        472392,
        708588,
        1180980,
    ]
    ordinary = sum(r**9 * freq for r, freq in sizes.items())
    distinct = sum(perm(r, 9) * freq for r, freq in sizes.items())
    assert (ordinary, distinct) == (43247971428, 484081920)

    # Independently enumerate the lift patterns in the 12-label example.
    # Sorting links counts each unordered set once. Every matching pair of
    # sets has exactly 9! simultaneous orderings under its translation.
    common = set.intersection(*(set(table[z]) for z in BINS))
    assert len(common) == 12
    lifts = Counter()
    for z in BINS:
        for c in combinations(sorted(table[z][nu] for nu in common), 9):
            lifts[tuple(x - c[0] for x in c[1:])] += 1
    assert Counter(lifts.values()) == {3: 220}
    pairs = factorial(9) * sum(n * (n - 1) for n in lifts.values())
    assert pairs == 6 * perm(12, 9) == 479001600

    # DL is a lower enclosure of binary entropy from check_shared.
    f = Fraction
    assert 9 * DL - 8 + f(".001") > f(".550599") > 1 - f(".45")
    u = f(".001") - 7 * f(".00012515") - f(".00000011")
    gain = 8 * (7 * u - f(".00021183") - f(".0001")) / 13
    assert gain > f(".000341")
    print("Directed translations by overlap", dict(sorted(sizes.items())))
    print(
        "Ordinary powers, distinct tuples, three-bin contribution",
        ordinary,
        distinct,
        pairs,
    )


if __name__ == "__main__":
    check()
