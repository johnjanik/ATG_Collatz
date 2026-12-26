"""Count rectangular substitutions, common partners and capacities on ordered nines."""

import csv
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import comb, perm

from pair_transfer import constant, minimum
from return_grids import tails

# Length, first-piece length and weight, reduced address depth.
CASES = ((30, 4, 3, 13), (31, 4, 3, 13), (32, 4, 3, 13), (33, 5, 4, 15))
HEADER = (
    "m",
    "first_length",
    "depth",
    "bits",
    "need_x",
    "need_y",
    "bins",
    "words",
    "base_nines",
    "pair_grids",
    "nine_grids",
    "static_bound",
    "adaptive_bound",
    "trimmed_bound",
    "rectangle_witnesses",
    "supported_nines",
)


def piece(length, weight):
    return tuple(
        constant(w)
        for w in range(1 << length)
        if w.bit_count() == weight and minimum(w, length) == 0
    )


def sample(m, n, v, h):
    k = next(j for j in range(m) if 3**j >= 1 << m)
    d, r = 3**k, 3 ** (v + 5)
    a = k - v - 5
    g = 3**a
    top = 2 * ((d + k * d // (3 << m)) >> h) + 1
    assert g <= top < 3 * g and 3**a < 2 ** (m - n - 7)
    inv = pow(1 << (m + h), -1, d)
    x, y = piece(n, v), piece(7, 5)
    source = Counter(
        (inv * (constant(w) << (n + 7)) % d) // g for w in tails(m - n - 7, a)
    )
    # Early changes fix the low label, so compute all bins from one tail histogram.
    bins = [Counter() for _ in range(r)]
    coefficients = (inv * 3**5 % r, (inv << n) % r)
    shifts = set()
    for u, w in product(x, y):
        offset = (u * coefficients[0] + w * coefficients[1]) % r
        assert offset not in shifts
        shifts.add(offset)
        for z, count in source.items():
            bins[(z + offset) % r][u, w] += count
    return x, y, coefficients, bins


def choices(seq):
    return {x: frozenset(y - x for y in seq if x != y) for x in seq}


def cut(values, need, trim):
    values = [v for v in values if v]
    if len(values) < need:
        return 0
    if not trim or need == 1:
        return sum(values) // need
    # Delete the most expensive choices and reduce the quota by the same amount.
    row = sorted(values, reverse=True)
    return min(sum(row[j:]) // (need - j) for j in range(need))


def adaptive(root, across, down, leaves, a, b, trim):
    """Use both reveal orders. A partial rectangle costs at most its own population."""
    first = [min(cap, cut(row, b, trim)) for cap, row in zip(across, leaves)]
    second = [min(cap, cut(col, a, trim)) for cap, col in zip(down, zip(*leaves))]
    return min(root, cut(first, a, trim), cut(second, b, trim))


@cache
def covering(counts):
    """Ordered samples using every represented second piece, by inclusion-exclusion."""
    return sum(
        (-1) ** (len(counts) - i) * perm(sum(c), 9)
        for i in range(1, len(counts) + 1)
        for c in combinations(counts, i)
    )


def cell(freq, x, y, horizontal, vertical, good, needs):
    """Count in a base bin by local integer changes and their common supports."""
    # Each nonzero first change has just one possible source link.
    assert sum(map(len, x.values())) == len(set().union(*x.values()))
    support, witnesses = Counter(), Counter()
    static, plain, trimmed = Counter(), Counter(), Counter()
    nines, pairs = 0, 0
    total = sum(freq.values())
    vert_caps = {
        dy: perm(sum(t for (_, w), t in freq.items() if dy in y[w]) - 2, 7)
        for dy in set().union(*y.values())
        if sum(t for (_, w), t in freq.items() if dy in y[w]) >= 2
    }

    for u, actions in x.items():
        rows = [dx for dx in actions if horizontal(dx)]
        if not rows:
            continue
        counts = {w: t for (p, w), t in freq.items() if p == u}
        if sum(counts.values()) < 2:
            continue
        full = set().union(*(y[w] for w in counts))
        cols = [dy for dy in full if vertical(dy)]
        steps = {dy: {dx for dx in rows if good(dx, dy)} for dy in cols}
        size = {dy: sum(t for w, t in counts.items() if dy in y[w]) for dy in cols}
        for dy, z in size.items():
            pairs += perm(z, 2) * len(steps[dy])
            nines += perm(z, 9) * len(steps[dy])
        usable = {dy for dy in cols if size[dy] >= 9 and steps[dy]}
        if not usable:
            continue
        # A supported nine can use only links that admit a single common dy.
        masks = set()
        for dy in usable:
            source = sorted(w for w in counts if dy in y[w])
            for j in range(1, len(source) + 1):
                masks.update(combinations(source, j))
        for mask in masks:
            c = tuple(sorted(counts[w] for w in mask))
            if sum(c) < 9:
                continue
            val = covering(c)
            allowed = usable.intersection(*(y[w] for w in mask))
            for a in range(1, len(x)):
                # There are at most two possible dx. At quota two both rows are needed.
                degrees = [
                    sum(all(t in steps[dy] for t in group) for dy in allowed)
                    for group in combinations(rows, a)
                ]
                for b in range(1, 4):
                    copies = sum(comb(k, b) for k in degrees)
                    witnesses[a, b] += copies * val
                    if copies:
                        support[a, b] += val
        # Group ordered pairs by their two second links.
        row_cap = perm(sum(counts.values()) - 2, 7)
        for w1, w2 in product(counts, repeat=2):
            if w2 < w1:
                continue
            mult = perm(counts[w1], 2) if w1 == w2 else 2 * counts[w1] * counts[w2]
            if not mult:
                continue
            common = list(usable & y[w1] & y[w2])
            if not common:
                continue
            across = [row_cap for dx in rows]
            down = [vert_caps[dy] for dy in common]
            leaves = [
                [perm(size[dy] - 2, 7) if dx in steps[dy] else 0 for dy in common]
                for dx in rows
            ]
            root = perm(total - 2, 7)
            one = sum(vert_caps[dy] for dy in cols if dy in y[w1] and dy in y[w2])
            for a, b in needs:
                # The untrimmed tests include all individual axes, including
                # choices with no full continuation.
                static[a, b] += mult * min(
                    root, sum(across) // a, one // b, sum(map(sum, leaves)) // (a * b)
                )
                plain[a, b] += mult * adaptive(root, across, down, leaves, a, b, False)
                trimmed[a, b] += mult * adaptive(root, across, down, leaves, a, b, True)
    for pair in needs:
        assert support[pair] <= witnesses[pair]
        assert support[pair] <= trimmed[pair] <= plain[pair] <= static[pair]
    return pairs, nines, static, plain, trimmed, witnesses, support


def rows(case):
    m, n, _v, h = case
    p, q, (s, t), bins = sample(*case)
    r = len(bins)
    x, y = choices(p), choices(q)
    needs = list(product(range(1, len(p)), range(1, 4)))
    by_size = defaultdict(list)
    for z, freq in enumerate(bins):
        size = sum(freq.values())
        if size >= 9:
            by_size[(size - 1).bit_length()].append(z)
    for b, address in sorted(by_size.items()):
        # Every corner must remain in this original size layer.
        band = set(address)
        num = Counter()
        totals = [Counter() for _ in range(5)]
        for z in address:
            freq = bins[z]
            size = sum(freq.values())
            num["words"] += size
            num["nines"] += perm(size, 9)

            def ok(dx, dy, z=z, band=band):
                return (z + s * dx + t * dy) % r in band

            pair, nine, *cost = cell(
                freq, x, y, lambda dx: ok(dx, 0), lambda dy: ok(0, dy), ok, needs
            )
            num["pairs"] += pair
            num["grids"] += nine
            for total, record in zip(totals, cost):
                total.update(record)
        for a, c in needs:
            yield (
                m,
                n,
                h,
                b,
                a,
                c,
                len(band),
                num["words"],
                num["nines"],
                num["pairs"],
                num["grids"],
                *(u[a, c] for u in totals),
            )


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for case in CASES:
        writer.writerows(rows(case))
        sys.stdout.flush()
