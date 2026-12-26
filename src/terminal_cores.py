"""Aggregate the repeated terminal tests on the 37-step family.

Histories have one distinguished anchor, with the other eight slots
in increasing order of first link. Scores are (0, a, b) in bits.
"""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod

from compatible_middle import constant
from scattered_bins import paths

M, K, H = 37, 24, 4
D, G = 3**K, 3**22
INV = pow(1 << (M + H), -1, D)
HEADER = (
    "a",
    "b",
    "tested",
    "initial",
    "first",
    "stable",
    "rounds",
    "raw_n",
    "first_n",
    "stable_n",
    "raw_square",
    "first_square",
    "stable_square",
    "peak",
    "largest_share_ppm",
    "stable_quarter",
    "stable_square_quarter",
    "stable_half",
    "stable_square_half",
    "with_box",
    "box_square",
)


def minimum(w, n):
    return min(range(n + 1), key=lambda i: 3 ** (w % (1 << i)).bit_count() << (n - i))


def pieces(n):
    at = 0 if n == 12 else 12
    return [
        w
        for w in range(1 << (n - 1), 1 << n)
        if w % 16 == 15 and w.bit_count() == 8 and minimum(w, n) == at
    ]


def record(w):
    ones = tuple(i for i in range(12) if (w >> i) & 1)
    return ones[:4] + (ones[7],)


def tables():
    """Group the actual common-bin combinations by their integer histories."""
    first = sorted(paths(12, 8), key=lambda z: z[1])
    labels = [INV * c * 3**16 % D for _, c in first]
    assert len(set(labels)) == len(labels) == 85
    cells = defaultdict(set)
    rows, columns = pieces(12), pieces(13)
    assert (len(rows), len(columns)) == (16, 30)
    for i, j in product(range(len(rows)), range(len(columns))):
        shift = INV * constant((rows[i] << 12) + (columns[j] << 24)) % D
        bins = defaultdict(list)
        for p, y in enumerate(labels):
            bins[((y + shift) % D) // G].append(p)
        for group in bins.values():
            for nine in combinations(group, 9):
                cells[nine].add((i, j))
    # With the chosen ordering, all feasible keys have one first vector each.
    # The terminal table is identical for the nine choices of anchor.
    keys = set()
    histories = set()
    result = {}
    for nine, table in cells.items():
        anchor = labels[nine[0]]
        gaps = [(labels[j] - anchor + D // 2) % D - D // 2 for j in nine]
        width = G - max(gaps) + min(gaps)
        assert width > 0
        result[nine] = (frozenset(table), width)
        for i in nine:
            differences = tuple(first[j][1] - first[i][1] for j in nine if j != i)
            key = differences, record(first[i][0])
            assert key not in keys
            keys.add(key)
            assert differences not in histories
            histories.add(differences)
    return result


def peel(table, row_min, col_min):
    """Return the simultaneous rounds, including the initial set."""
    rounds = [table]
    while rounds[-1]:
        live = rounds[-1]
        rows = Counter(i for i, j in live)
        cols = Counter(j for i, j in live)
        nxt = {(i, j) for i, j in live if rows[i] >= row_min and cols[j] >= col_min}
        # The full-mask test uses the old set in a simultaneous round.
        if len(live) < row_min * col_min:
            nxt = set()
        if nxt == live:
            break
        rounds.append(nxt)
    return rounds


def stable(table, scores, discount=Fraction(1)):
    """General mask test with thresholds product(scores[i])/discount.

    Scores are exponentiated and may be rational. The empty mask has
    threshold 1/discount. Classes are recomputed after each simultaneous pass.
    """
    live = set(table)
    tests = [
        (
            tuple(i for i in range(len(scores)) if not (mask >> i) & 1),
            prod(
                (Fraction(x) for i, x in enumerate(scores) if (mask >> i) & 1),
                start=Fraction(1),
            )
            / discount,
        )
        for mask in range(1 << len(scores))
    ]
    while live:
        keep = live.copy()
        for outside, minimum_size in tests:
            if minimum_size <= 1:
                continue
            classes = defaultdict(list)
            for v in live:
                classes[tuple(v[i] for i in outside)].append(v)
            for group in classes.values():
                if len(group) < minimum_size:
                    keep.difference_update(group)
        if keep == live:
            return live
        live = keep
    return live


def summarize(a, b, outcomes):
    # Each multiset entry represents the nine possible anchor choices.
    n0, n1, n2, rounds = zip(*outcomes)
    cols = n0, n1, n2
    sq = [9 * sum(n * n for n in here) for here in cols]
    peak = max(n2)
    return (
        a,
        b,
        9 * len(n0),
        *(9 * sum(n > 0 for n in here) for here in cols),
        max(rounds),
        *(9 * sum(here) for here in cols),
        *sq,
        peak,
        (10**6 * peak**2 // sq[2] if peak else 0),
    )


def rectangles(table):
    """Possible rectangle sizes, closing each column set under common rows."""
    rows = defaultdict(set)
    for i, j in table:
        rows[i].add(j)
    intersections = {frozenset(range(30))}
    for row in rows.values():
        intersections |= {cols & row for cols in intersections}
    return {
        (sum(cols <= row for row in rows.values()), len(cols))
        for cols in intersections
        if cols
    }


def scan(cells):
    # Many different first-piece lists have the same table. Reuse the
    # computation while retaining its full multiplicity in the sum.
    kinds = Counter(cells.values())
    boxes = {t: rectangles(t) for t in {t for t, _ in kinds}}
    for a, b in product(range(5), range(5)):
        outcomes = []
        diagnostics = [0] * 6
        for (table, width), count in kinds.items():
            states = peel(table, 1 << b, 1 << a)
            final = len(states[-1])
            outcomes.extend(
                [
                    (
                        len(table),
                        len(states[min(1, len(states) - 1)]),
                        final,
                        len(states) - 1,
                    )
                ]
                * count
            )
            best = max(
                (u * v for u, v in boxes[table] if u >= 1 << a and v >= 1 << b),
                default=0,
            )
            assert best <= final
            for i, n in enumerate(
                (final if 4 * width >= G else 0, final if 2 * width >= G else 0, best)
            ):
                diagnostics[2 * i] += 9 * count * int(n > 0)
                diagnostics[2 * i + 1] += 9 * count * n * n
        yield (*summarize(a, b, outcomes), *diagnostics)


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(scan(tables()))
