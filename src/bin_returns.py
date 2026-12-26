"""Cross-bin recurrence for signed pair histories and their fixed exteriors."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, perm, prod

from pair_transfer import CAPS, CASES, bins_for, setup

HEADER = (
    "m",
    "piece",
    "depth",
    "bin_bits",
    "cap",
    "bins",
    "words",
    "nines",
    "ordered_pairs",
    "signed_histories",
    "repeated_histories",
    "repeated_pairs",
    "cross_num",
    "cross_den",
    "cap_only",
    "history_first",
    "history_removed",
    "history_rounds",
    "masks_first",
    "masks_removed",
    "masks_rounds",
    "left",
)


def tables(words, groups):
    alphabet = list(map(set, zip(*words.values())))
    sizes = [Counter(y - x for x in seq for y in seq) for seq in alphabet]
    blocks = len(sizes)
    masks = list(range(1 << blocks))
    codes = {}
    den = []
    pairs = {}
    gaps = Counter()
    cross = Fraction(0)
    for group in groups:
        counts = Counter()
        for a, b in combinations(sorted(group), 2):
            x, y = words[a], words[b]
            delta = tuple(v - u for u, v in zip(x, y))
            if delta < tuple(-d for d in delta):
                x, y = y, x
                delta = tuple(-d for d in delta)
            counts[delta] += 1
            ids = []
            for mask in masks:
                key = (
                    delta,
                    mask,
                    tuple(t for i, t in enumerate(x) if not mask >> i & 1),
                )
                if key not in codes:
                    codes[key] = len(den)
                    den.append(
                        prod(sizes[i][d] for i, d in enumerate(delta) if mask >> i & 1)
                    )
                ids.append(codes[key])
            pairs[a, b] = tuple(ids)
        for delta, count in counts.items():
            full = codes[delta, masks[-1], ()]
            # Earlier/later bins in both orders, both signs.
            cross += Fraction(4 * count * gaps[delta], den[full])
            gaps[delta] += count
    repeated = Counter()
    place = {x: i for i, g in enumerate(groups) for x in g}
    distinct = defaultdict(set)
    for (a, b), ids in pairs.items():
        distinct[ids[-1]].add(place[a])
    for ids in pairs.values():
        if len(distinct[ids[-1]]) > 1:
            repeated[ids[-1]] += 1
    stats = (
        2 * len(pairs),
        2 * len(gaps),
        2 * len(repeated),
        2 * sum(repeated.values()),
        cross.numerator,
        cross.denominator,
    )
    return pairs, den, stats


SCALE = 1 << 40


@lru_cache(None)
def seventh_interval(x):
    """Enclose the seventh root in an interval of width at most 2^-40."""
    y = x.numerator * SCALE**7
    lo, hi = 0, SCALE + 1
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid**7 * x.denominator <= y:
            lo = mid
        else:
            hi = mid
    return lo, lo + int(lo**7 * x.denominator != y)


def peel(groups, pairs, den, cap, all_masks):
    active = list(map(sorted, groups))
    initial = sum(comb(len(g), 9) for g in active)
    first = rounds = 0
    while active:
        counts = Counter(
            k for g in active for edge in combinations(g, 2) for k in pairs[edge]
        )
        assert all(n <= den[i] for i, n in counts.items())
        keep = []
        for g in active:
            n = len(g)
            if n <= cap:
                continue
            low = Counter()
            high = Counter()
            for edge in combinations(g, 2):
                ids = pairs[edge]
                weights = ids if all_masks else ids[-1:]
                value = min(Fraction(counts[k], den[k]) for k in weights)
                l, u = seventh_interval(value)
                for x in edge:
                    low[x] += l
                    high[x] += u
            cut = perm(cap - 2, 7) * ((n - 1) * SCALE) ** 7
            coeff = perm(n - 2, 7)
            new = []
            for x in g:
                if coeff * low[x] ** 7 > cut:
                    new.append(x)
                else:
                    assert coeff * high[x] ** 7 <= cut
            if len(new) >= 9:
                keep.append(new)
        if active == keep:
            break
        rounds += 1
        if rounds == 1:
            first = initial - sum(comb(len(g), 9) for g in keep)
        active = keep
    return first, initial - sum(comb(len(g), 9) for g in active), rounds


def rows():
    for length, w, minima, depths in CASES:
        m = length * len(w)
        words = setup(length, w, minima)
        for h in depths:
            bins = bins_for(words, m, sum(w), h)
            bands = defaultdict(list)
            for g in bins.values():
                if len(g) >= 9:
                    bands[(len(g) - 1).bit_length()].append(g)
            for bits, groups in sorted(bands.items()):
                pairs, den, stats = tables(words, groups)
                nines = sum(comb(len(g), 9) for g in groups)
                for cap in CAPS:
                    coarse = peel(groups, pairs, den, cap, False)
                    fine = peel(groups, pairs, den, cap, True)
                    small = sum(comb(len(g), 9) for g in groups if len(g) <= cap)
                    assert small <= coarse[1] <= fine[1] <= nines
                    yield (
                        m,
                        length,
                        h,
                        bits,
                        cap,
                        len(groups),
                        sum(map(len, groups)),
                        nines,
                        *stats,
                        small,
                        *coarse,
                        *fine,
                        nines - fine[1],
                    )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(rows())
