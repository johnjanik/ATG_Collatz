"""Finite checks for the fixed-terminal, first-passage and residue arguments."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from io import StringIO
from itertools import product
from pathlib import Path
from subprocess import check_output

ROOT = Path(__file__).resolve().parents[1]
LIMIT = 10**11


def table(name):
    with (ROOT / "data" / (name + ".csv")).open() as file:
        rows = csv.reader(file)
        next(rows)
        return [tuple(map(int, row)) for row in rows]


def step(x):
    return (3 * x + 1) // 2 if x % 2 else x // 2


def parameters():
    low, high = F("1.584962"), F("1.584963")
    assert 2**1584962 < 3**1000000 < 2**1584963
    # The two functions a-a/(j+1-2/(2-a)) are increasing on this
    # enclosure. Their first derivatives are bounded from below here.
    cmax = 2 / (2 - high)
    assert 1 - 1 / (21 - cmax) - high * (cmax**2 / 2) / (21 - cmax) ** 2 > 0
    for a in (low, high):
        c = 2 / (2 - a)
        assert F("1.4870109") < a - a / (21 - c) < F("1.4870119")
        assert F("1.5411555") < a - a / (41 - c) < F("1.5411567")
        assert F(".043806") < a / (41 - c) < F(".043807")
        assert F(".097951") < a / (21 - c) < F(".097952")
    for x, y in (
        (low, high),
        (F("1.4870109"), F("1.4870119")),
        (F("1.5411555"), F("1.5411567")),
    ):
        assert all(int(x * d) == int(y * d) for d in range(1, 513))
    for d in range(1, 513):
        assert 1584962 * d // 1000000 == (3**d).bit_length() - 1
        lo = 14870109 * d // 10000000
        hi = 15411567 * d // 10000000
        assert not in_band(d, lo) and in_band(d, lo + 1) == (lo < hi)
        assert not in_band(d, hi + 1) and in_band(d, hi) == (lo < hi)
    assert 3**40 < 2**64 and (LIMIT + 2**30 + 1) * 3**30 < 2**94
    print("Certified scan thresholds by integer powers and rational bounds.")


def in_band(d, s):
    return 14870110 * d <= 10000000 * s <= 15411556 * d


def anchor_points(x):
    # Exact odd-to-odd readings. Stop as soon as a prefix falls below
    # its multiplicative barrier. The state itself can still be larger.
    y = x
    s = 0
    for d in range(1, 513):
        y = 3 * y + 1
        while y % 2 == 0:
            y //= 2
            s += 1
        if 3**d < 1 << s:
            return
        if y < 3**d and in_band(d, s):
            yield d, s, y
    raise AssertionError("depth limit")


def inverse_residue(vals):
    d = len(vals)
    modulus = 3**d
    s = 0
    z = 0
    for i, a in enumerate(reversed(vals)):
        s += a
        z += 3**i * pow(2, -s, modulus)
    return z % modulus


def inverse_search():
    # Enumerate valuation words instead of testing input residues.
    rows = defaultdict(list)

    def extend(vals, s):
        d = len(vals) + 1
        for e in range(s + 1, (3**d).bit_length()):
            word = vals + [e - s]
            if in_band(d, e):
                y = inverse_residue(word)
                if y % 2:
                    x = y
                    for a in reversed(word):
                        q = (x << a) - 1
                        assert q % 3 == 0
                        x = q // 3
                    assert 0 < x < 1 << e and x % 2
                    rows[d, e].append((x, y))
            if d < 13:
                extend(word, e)

    extend([], 0)
    return [(d, s, len(pairs), *min(pairs)) for (d, s), pairs in sorted(rows.items())]


def check_scan(compiled):
    rows = table("suffix_scan")
    assert len({row[0] for row in rows}) == 292
    assert len(rows) == 1579 and sum(t[2] for t in rows) == 2254476430
    assert len({(d, s) for d, s, *_ in rows}) == len(rows)
    assert rows == sorted(rows)
    assert [row for row in rows if row[0] <= 13] == inverse_search()
    winners = defaultdict(dict)
    for d, s, count, x, y in rows:
        assert count > 0 and x % 2 and x <= LIMIT and y % 2
        winners[x][d] = (s, y)
    for x, records in winners.items():
        z = x
        s = 0
        vals = []
        for d in range(1, max(records) + 1):
            q = 3 * z + 1
            a = (q & -q).bit_length() - 1
            z = q >> a
            s += a
            vals.append(a)
            assert 3**d >= 1 << s
            if d in records:
                assert in_band(d, s) and records[d] == (s, z)
                assert z == inverse_residue(vals)
    mark = 83987887551
    assert rows[-1] == (300, 461, 1, mark, 1930923521421365)
    assert all(x == mark and n == 1 for d, s, n, x, y in rows if d >= 288)
    assert {d for d, s, n, x, y in rows if d >= 288} == set(range(288, 301))
    y = mark
    s = 0
    for d in range(1, 338):
        y = 3 * y + 1
        while y % 2 == 0:
            y //= 2
            s += 1
        assert (3**d >= 1 << s) == (d < 337)
        if d == 301:
            assert s == 466 and not in_band(d, s)
    assert (s, y) == (535, 46029029533)
    assert (mark, 441, 80, 9, 737, 442, 596944661928137512, mark) in table(
        "island_starts"
    )
    for i in range(737):
        assert mark > 1
        mark = step(mark)
    assert mark == 1
    print("Reconstructed", len(rows), "least-anchor witnesses in both directions.")
    if compiled:
        for cutoff, split in [(197, 3), (8191, 9), (65536, 17), (100000, 11)]:
            groups = defaultdict(list)
            for x in range(1, cutoff + 1, 2):
                for d, s, y in anchor_points(x):
                    groups[d, s].append((x, y))
            expected = [
                (d, s, len(pairs), *min(pairs))
                for (d, s), pairs in sorted(groups.items())
            ]
            data = check_output(
                [ROOT / "build/suffix_scan", str(cutoff), str(split)], text=True
            )
            actual = [
                tuple(map(int, row)) for row in list(csv.reader(StringIO(data)))[1:]
            ]
            assert actual == expected
        print("Matched four compiled searches to literal forward scans.")


def simultaneous():
    # Finite shifts of the last qualifying start. Some shifted starts
    # exceed the search cutoff, so compute these paths separately.
    H = 80_000_000_000
    d = 265
    states = [83_987_887_551]
    vals = []
    for _ in range(d + 29):
        z = 3 * states[-1] + 1
        a = (z & -z).bit_length() - 1
        states.append(z >> a)
        vals.append(a)
    shifts = [0, 1, 2, 3, 4, 6, 7, 28, 29]
    assert [states[q] for q in shifts] == [
        83987887551,
        125981831327,
        188972746991,
        283459120487,
        425188680731,
        478337265823,
        717505898735,
        873739496575,
        1310609244863,
    ]
    weight = F(0)
    for q, i in zip(shifts, [0, 1, 2, 3, 4, 4, 5, 5, 6]):
        word = vals[q : q + d]
        s = 0
        for j, a in enumerate(word, 1):
            s += a
            assert 3**j > 1 << s
        assert in_band(d, s)
        assert s == (407 if q < 5 else 406 if q < 8 else 408)
        y = states[q + d]
        assert y == inverse_residue(word)
        b = F(y << s, 3**d)
        assert 0 < b - states[q] < 5
        assert H * F(3, 2) ** i < b < H * F(3, 2) ** (i + 1)
        weight += H / b
    assert F("2.91259") < weight < F("2.91260")
    print("Verified nine shifts at depth 265 in seven consecutive intervals.")


def columns():
    states = table("suffix_cells")
    assert (729, 20, 742, 448, 7) in states
    starts = [row[0] for row in table("island_starts")]
    data = Counter()
    for n in starts:
        x = n
        e = w = 0
        while x != 1:
            for k, b in [(729, 460), (731, 461), (740, 467)]:
                if k <= e < 2 * k and -30 * k <= k * w - b * e < 0:
                    data[k, x, e, w] += 1
            w += x % 2
            e += 1
            x = step(x)
    assert [(*key, v) for key, v in sorted(data.items())] == states
    for k, targets, visits in [(729, 82, 2433), (731, 76, 2157), (740, 49, 1098)]:
        group = [(y, e, w, n) for grid, y, e, w, n in states if grid == k]
        assert len({y for y, *_ in group}) == targets
        assert sum(n for *_, n in group) == visits
        assert max(n for *_, n in group) == 7
        assert (
            len({(e, o) for y, e, o, n in group}) == {729: 236, 731: 215, 740: 131}[k]
        )
        assert max(Counter((y, e) for y, e, w, n in group).values()) == 2
    print("Checked", len(states), "primary endpoint and cell counts.")


def first_passage():
    # First passages for exact integer drops and the reversal ballot bound.
    from math import comb

    for length in range(1, 16):
        freq = Counter()
        for bits in product((0, 1), repeat=length):
            w = prev = 0
            for i, bit in enumerate(bits, 1):
                w += bit
                drop = i - (3**w - 1).bit_length()
                if i == length and drop > prev:
                    freq[drop, w] += 1
                prev = max(prev, drop)
        for w in range(length):
            l = length - (3**w - 1).bit_length()
            if l < 1:
                continue
            assert (l + (3**w - 1).bit_length()) == length
            assert freq[l, w] <= comb(length, w)
            if length >= 2:
                assert freq[l, w] * (length - 1) >= comb(length - 1, w) * (l - 1)
    print("Checked all stopped-prefix counts through 15 bits.")


def family():
    k = 729
    length = 421
    b = (1 << length) - 1
    y = 3**length - 1
    assert b % 3 and y.bit_length() == 668 and y % 4 == 2
    assert 4 * (64**54) * b < y * 3**54
    copies = 0
    witnesses = 0
    for e in range(729, 754):
        rows = [o for o in range(k) if -30 * k <= k * o - 460 * e < 0]
        assert len(rows) == 30
        for o in rows:
            d = o - length
            assert 9 <= d <= 54 and e >= length + 6 * d + 8
            copies += 2**d
            # Only the two extreme choices are replayed at large depth.
            for side in (0, 1):
                z = b
                t = length
                for _ in range(d):
                    choices = [a for a in range(1, 7) if (z << a) % 9 in (4, 7)]
                    assert len(choices) == 2
                    a = choices[side]
                    z = ((z << a) - 1) // 3
                    t += a
                z <<= e - t
                assert z <= 1 << 718
                seen = set()
                count = 0
                for _ in range(e):
                    assert z > 1 and z not in seen
                    seen.add(z)
                    if z % 2:
                        z = 3 * z + 1
                        count += 1
                        assert z not in seen
                        seen.add(z)
                    z //= 2
                assert z == y and count == o and z not in seen
                witnesses += 1
    assert copies == 84839966387624448
    print("Checked", witnesses, "paths and the lower count in all 750 cells.")


if __name__ == "__main__":
    parameters()
    first_passage()
    check_scan("--compiled" in sys.argv)
    simultaneous()
    columns()
    family()
