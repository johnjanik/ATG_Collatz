"""Verify the common grid, block tests, moment identities and asymptotic constants."""

import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from check_overlap import log2_interval
from check_sieve import direct, edge, viable
from remainder_profile import branches, cuts
from run_common import run

DATA = Path(__file__).resolve().parents[1] / "data"


def read(name):
    with (DATA / (name + ".csv")).open() as file:
        rows = csv.reader(file)
        next(rows)
        for row in rows:
            yield tuple(map(int, row))


def entropy_check(m, k, h):
    d = k**k * (m - k) ** (m - k)
    assert d << h <= m**m < d << (h + 1)


def check_branches(binaries):
    tables = defaultdict(list)
    for row in read("remainder_branches"):
        tables[row[:2]].append(row)
    assert list(tables) == [(8, 6), (12, 8), (14, 11), (19, 12), (30, 19)]
    for (m, k), rows in tables.items():
        _, _, h, n, V, X = rows[0][:6]
        entropy_check(m, k, h)
        Q, D, H = 1 << m, 3**k, 1 << h
        assert 3 << (n - 1) <= (3 + k) * D < 3 << n
        assert V == (D + k * D // (3 * Q)) // H and 2 * V + 1 < D
        assert len(rows) == n + 1
        if binaries:
            assert list(branches(m, k)) == rows
        if m < 30:
            # Literal least input, signed remainders, direct folding at all depths.
            chosen = {}
            for t, x, C in viable(m, k):
                chosen.setdefault(t % Q, (t, C))
            assert len(chosen) == X
            diff = Counter()
            for t, C in chosen.values():
                for v in range(-V, V + 1):
                    z = C - (Q * H * v) % D
                    diff[z] += 1
            residues = Counter()
            for z, mult in diff.items():
                residues[z * pow(Q, -1, D) % D] += mult
            cells = Counter(t % H for t in chosen)
            for c, nrows in cells.items():
                for origin in range(c, D, H):
                    assert residues[origin] >= nrows
            for origin, mass in residues.items():
                assert mass <= sum(cells[(origin + j * D) % H] for j in range(-4, 5))
        else:
            assert (n, V, X) == (33, 4, 1900411)
        total = (2 * V + 1) * X
        for i, row in enumerate(rows):
            assert row[:7] == (m, k, h, n, V, X, i)
            occupied, peak = row[7:9]
            a, b, c, d, e = row[9:]
            assert 1 <= occupied <= min(1 << i, total)
            assert occupied <= total <= peak * occupied
            if i == 0:
                assert a == ((1 << n) + total) ** 9
            if i < n:
                assert a + 36 * b + 126 * c + 84 * d + 9 * e == 256 * rows[i + 1][9]
            else:
                assert b == c == d == e == 0
            assert a >= b >= c >= d >= e >= 0
            if m < 30:
                level = Counter()
                for value, f in diff.items():
                    level[value % (1 << i)] += f
                assert (len(level), max(level.values())) == (occupied, peak)
                expect = [0] * 5
                expect[0] = ((1 << i) - occupied) * (1 << (9 * (n - i)))
                nxt = Counter()
                for value, f in diff.items():
                    nxt[value % (2 << i)] += f
                for y, f in level.items():
                    z = (1 << (n - i)) + f
                    s = nxt[y] - nxt[y + (1 << i)]
                    for j in range(5 if i < n else 1):
                        expect[j] += z ** (9 - 2 * j) * s ** (2 * j)
                assert tuple(expect) == row[9:]
        if m == 30:
            assert rows[-1][7:9] == (17077852, 2)
            assert rows[28][8] == 2 and rows[27][8] > 2
            assert rows[0][8] == 17103699
    print(
        "All branch identities passed. Direct differences and class bounds checked through m=19."
    )


def check_cuts(binaries):
    tables = defaultdict(list)
    for row in read("remainder_cuts"):
        tables[row[:2]].append(row)
    assert list(tables) == [(12, 8), (14, 12), (17, 11), (19, 12)]
    for (m, k), rows in tables.items():
        assert len(rows) == m + 1
        h = rows[0][2]
        entropy_check(m, k, h)
        if binaries:
            assert list(cuts(m, k)) == rows
        q = 1 << m
        true = {t % q for t, _, _ in viable(m, k)}
        hist = Counter(t % (1 << h) for t in true)
        summary = (len(true), max(hist.values()), sum(t**9 for t in hist.values()))
        for i, row in enumerate(rows):
            assert row[:4] == (m, k, h, i) and row[-3:] == summary
            assert all(a >= b for a, b in zip(row[4:], row[7:]))
            assert row[12] <= (4 * (m + 1) ** 2) ** 9 * summary[-1]
            if i:
                assert row[4] <= rows[i - 1][4]
            if i == m:
                assert row[4:] == 4 * summary
            # Independent small checks: build suffixes by enumerating parity strings
            # and try all interval endpoints on prefix inputs. Recover the corrected x.
            if m > 14:
                continue
            shift = 1 << i
            length = m - i
            M = 1 << length
            options = defaultdict(set)
            for word in range(M):
                w = k - word.bit_count()
                if not 0 <= w <= i or 3**w < shift:
                    continue
                S, j = 0, w
                for b in range(length):
                    if word & (1 << b):
                        j += 1
                        S = 3 * S + (1 << b)
                    if 3**j < 1 << (i + b + 1):
                        break
                else:
                    options[w].add(S)
            per_weight = {}
            for w, values in options.items():
                R = 3 ** (k - w)
                groups = defaultdict(dict)
                for s in values:
                    groups[s % R][s // (R * (m + 1))] = s
                per_weight[w] = (R, min(values), max(values), groups)
            collected = [set() for _ in range(4)]
            for x in range(q):
                w, y = 0, x
                for j in range(i):
                    w += y & 1
                    y = (3 * y + 1) // 2 if y & 1 else y // 2
                    if 3**w < 2 << j:
                        break
                else:
                    if w not in per_weight:
                        continue
                    R, lo, hi, groups = per_weight[w]
                    for t in range((R * y + lo - 1) // M + 1, (R * y + hi) // M + 1):
                        if t % 3 == 0:
                            continue
                        z = M * t - R * y
                        collected[0].add(t % q)
                        if z in options[w]:
                            collected[3].add(t % q)
                        if z % R not in groups:
                            continue
                        collected[1].add(t % q)
                        band = z // (R * (m + 1))
                        if band not in groups[z % R]:
                            continue
                        collected[2].add(t % q)
                        S = groups[z % R][band]
                        err = (z - S) // R
                        b = (err * pow(3**w, -1, M)) % M
                        xp = (x + shift * b) % q
                        diff = (xp - x) // shift
                        tp = t + R * ((3**w * diff - err) // M)
                        assert tp % q in true and abs(err) <= m
            for j, group in enumerate(collected):
                freq = Counter(t % (1 << h) for t in group)
                assert (
                    len(group),
                    max(freq.values()),
                    sum(v**9 for v in freq.values()),
                ) == row[4 + 3 * j : 7 + 3 * j]
    print(
        "All cut profiles passed. Independent enumeration verified every quotient correction at 12 and 14."
    )


def grid_tree(m, k, h, target, mode, probe=False):
    """Search via interval left ends and an independent recursive complete-graph test."""
    q, D, H = 1 << m, 3**k, 1 << h
    L = q // H

    @cache
    def extrema(i, w):
        if w > k or w + m - i < k or 3**w < 1 << i:
            return None
        if i == m:
            return 0, 0
        choices = []
        for bit in (0, 1):
            pred = extrema(i + 1, w + bit)
            if pred:
                shift = (1 << i) * 3 ** (k - w - 1) if bit else 0
                choices.extend(v + shift for v in pred)
        return min(choices), max(choices)

    a, b = extrema(0, 0)
    labels = []
    for v in range((D + b // q) // H + 1):
        P = q * H * v
        for dx in range((P - b - 1) // D + 1, (P - a) // D + 2):
            labels.append((v, dx, P - D * dx))

    @cache
    def linked(r, s):
        return (labels[r][0] - labels[s][0]) % L and (
            not mode or edge(D, labels[r], labels[s])
        )

    def exists(items, count):
        if count == 1:
            return bool(items)
        for j, r in enumerate(items):
            if len(items) - j < count:
                break
            if exists([s for s in items[j + 1 :] if linked(r, s)], count - 1):
                return True
        return False

    def keep(intervals):
        if len(intervals) > 64:
            return True
        for left in {p for p, r in intervals.values() if p <= r}:
            active = [j for j, (p, r) in intervals.items() if p <= left <= r]
            for bad in range(3):
                part = [j for j in active if labels[j][0] % 3 != bad]
                if len(part) >= target and exists(part, target):
                    return True
        return False

    def allowed(i, A, index):
        _v, dx, rho = labels[index]
        x = (A + dx) % (1 << i)
        w, y = 0, x
        for b in range(i):
            w += y & 1
            y = (3 * y + 1) // 2 if y & 1 else y // 2
            if 3**w < 2 << b:
                return None
        remaining = extrema(i, w)
        if not remaining:
            return None
        partial = ((y << i) - 3**w * x) * 3 ** (k - w)
        lo = max(0, partial + remaining[0] - rho)
        hi = min(D - 1, partial + remaining[1] - rho)
        if lo > hi:
            return None
        if mode == 2:
            return 0, D - 1
        # Write phi = 2^i * t - D*A. Retain an interval in t.
        return (lo + D * A - 1) // (1 << i) + 1, (hi + D * A) // (1 << i)

    if probe:
        # Independently list all the cliques at one surviving control node.
        from itertools import combinations

        from check_sieve import smooth

        assert (m, k, h, target, mode) == (122, 77, 115, 9, 1)

        def cliques(vertices, goal):
            if goal == 0:
                yield ()
                return
            for j, v in enumerate(vertices):
                if len(vertices) - j < goal:
                    break
                for rest in cliques(
                    [w for w in vertices[j + 1 :] if linked(v, w)], goal - 1
                ):
                    yield (v, *rest)

        for level, expected in ((27, 35), (33, 27)):
            A = 2551969639 % (1 << level)
            iv = {
                j: x
                for j in range(len(labels))
                if (x := allowed(level, A, j)) is not None
            }
            assert len(iv) == expected and not keep(iv)
            matches = [
                (bad, v)
                for bad in range(3)
                for v in cliques([j for j in iv if labels[j][0] % 3 != bad], 9)
            ]
            assert len(matches) == 1 and matches[0][0] == 2
            chosen = {(labels[i][0], labels[i][2] // D): i for i in matches[0][1]}
            assert set(chosen) == {
                (3, 9),
                (7, 16),
                (22, 5),
                (24, 15),
                (54, 14),
                (85, 13),
                (96, 4),
                (100, 11),
                (115, 0),
            }
            assert all(iv[i][0] <= iv[i][1] for i in chosen.values())
            assert (iv[chosen[115, 0]][0] * (1 << level) - D * A) * 1000 > 954 * D
            assert (iv[chosen[7, 16]][1] * (1 << level) - D * A) * 1000 < 29 * D
            assert (iv[chosen[24, 15]][1] * (1 << level) - D * A) * 1000 < 459 * D
            for i, j in combinations(chosen.values(), 2):
                v, x, c = (abs(l - r) for l, r in zip(labels[i], labels[j]))
                assert 1000 * (v // smooth(v)) * c > 1043 * D * smooth(x)
            assert 1043**8000 > 1000**8000 * (1 << 122)
        print(
            "The unique nine-clique at the control prefix passed all 36 exact tests but has disjoint remainder intervals."
        )
        return

    visits = [0] * (m + 1)
    counts = [0] * (m + 1)

    def dfs(i, A, prior):
        now = {j: iv for j in prior if (iv := allowed(i, A, j)) is not None}
        if i > 0 and len(now) < target:
            return
        visits[i] += 1
        if not keep(now):
            return
        counts[i] += 1
        if i < m:
            dfs(i + 1, A, now)
            dfs(i + 1, A + (1 << i), now)

    dfs(0, 0, range(len(labels)))
    return [
        (m, k, h, target, mode, len(labels), i, v, c)
        for i, (v, c) in enumerate(zip(visits, counts))
    ]


def check_search(binaries):
    tables = defaultdict(list)
    for row in read("common_search"):
        tables[row[:5]].append(row)
    expected = []
    for m in range(85, 123):
        for k in range(1, 636 * m // 1000 + 1):
            if 3**k >= 1 << m:
                h = (m**m // (k**k * (m - k) ** (m - k))).bit_length() - 1
                expected.extend((m, k, h, 9, mode) for mode in (1, 2))
    assert list(tables) == expected and len(tables) == 40
    assert 27 * 3**77 < 1 << 127
    levels = dict(
        zip(
            (85, 87, 90, 93, 95, 96, 98, 101, 103, 104, 106, 107, 109, 112, 114),
            (8, 6, 7, 8, 7, 16, 13, 15, 12, 16, 13, 20, 16, 18, 15),
            strict=True,
        )
    )
    # First empty level and total surviving nodes of both runs on page 16.
    extended = {
        115: ((77, 11114177), (84, 11905477)),
        117: ((16, 13713), (16, 13713)),
        118: ((87, 50122506), (100, 71029906)),
        120: ((59, 5188497), (70, 5724116)),
        122: ((27, 474176), (34, 475145)),
    }
    for args, rows in tables.items():
        m, k, h, _, mode = args
        assert len(rows) == m + 1 and rows[0][-2] == 1
        assert 1 << m <= 3**k < 2 << m and m - h <= 7
        empty = [r[-1] for r in rows].index(0)
        if m <= 114:
            assert empty == levels[m]
        else:
            assert (empty, sum(r[-1] for r in rows)) == extended[m][mode - 1]
        if mode == 2:
            joint = tables[(*args[:4], 1)]
            assert all(r[-1] >= a[-1] for r, a in zip(rows, joint))
            if m <= 114 or m == 117:
                assert [r[5:] for r in rows] == [r[5:] for r in joint]
        for i, row in enumerate(rows):
            assert row[6] == i and 0 <= row[-1] <= row[-2]
            if i:
                assert row[-2] <= 2 * rows[i - 1][-1]
        if m in (85, 87):
            assert rows == grid_tree(*args)
    print(
        "All 40 search profiles end at zero. Control comparisons and independent trees at 85 and 87 passed."
    )
    if not binaries:
        return
    hits = Counter()
    changes = 0
    for m, k in [(9, 6), (12, 8), (14, 9), (17, 11), (19, 12)]:
        trials = []
        for mode in (0, 1, 2):
            args = m, k, m - 6, 2, mode
            rows = run(*args)
            assert rows == grid_tree(*args)
            real = direct(*args)
            assert all(a <= r[-1] for a, r in zip(real, rows))
            hits[mode] += real[-1]
            trials.append(rows)
        changes += trials[1][-1][-1] < trials[2][-1][-1]
    assert all(hits[v] for v in (0, 1, 2)) and changes
    print("All 15 small searches matched independent trees, including positive cases.")


def entropy_range(l, r):
    assert F(1, 2) < l <= r < 1

    def side(x, j):
        return -x * log2_interval(x)[j] - (1 - x) * log2_interval(1 - x)[j]

    return side(r, 1), side(l, 0)


def check_constants():
    alpha, b = log2_interval(3)
    p, P = F(".6309297535714"), F(".6309297535715")
    assert p < 1 / b < 1 / alpha < P
    d, D = entropy_range(p, P)
    assert F(".00222024") < 1 / (9000 * (1 - d)) < 1 / (9000 * (1 - D)) < F(".00222025")
    assert 8 + log2_interval(F(".636") ** 9 + F(".364") ** 9)[1] < F("2.134")
    assert F("2.134") * F(".00046") < F(".000982")
    # Weight depending on the omitted fraction t in the interval obstruction.
    for t in (F(".00021"), F(".00024")):
        e, E = (alpha - 1) * t, (b - 1) * t
        s, S = p * (1 - t) + t, P * (1 - t) + t
        a, A = entropy_range(s, S)
        assert p < s < S < F(".636")
        r = (p * (1 - t) - E) / (1 - t - e)
        R = (P * (1 - t) - e) / (1 - t - E)
        z, Z = entropy_range(r, R)
        gain = t + e + (1 - t - E) * z - A
        if t == F(".00021"):
            assert gain > F(".00011169") and 9 * gain > F(".0010052")
        else:
            assert gain > F(".00012765") > F(1, 8000) and 9 * gain > F(".0011489")
            # Lower bound on the actual continuation exponents via rotations.
            dl, du = s - P, S - p
            full = entropy_range(p - du, P - dl)[0]
            partial = a * entropy_range(p - du / a, P - dl / A)[0]
            assert full + F(32, 9) * (8 * partial + a + 9 * gain) > F("30.00028")
    # Fixed halfway cut, upper edge of the admissible interval.
    s = F(".636")
    e, E = alpha * s - 1, b * s - 1
    a, A = entropy_range(s, s)
    half = F(1, 2)
    l = (s - P / 2 - E) / (half - e)
    u = (s - p / 2 - e) / (half - E)
    z, Z = entropy_range(l, u)
    f = (half - E) * z + d / 2
    top = (half - e) * Z + D / 2
    assert F(".94066572") < f < top < F(".94066573")
    assert F(".00274840") < f + e - A < top + E - a < F(".00274841")
    assert 9 * (f + e - A) > F(".0247356")
    assert A - f + F(1, 9000) < F(".00539887")
    assert f + e - A - F(1, 9000) > F(".00263729")
    print(
        "Rational bounds verified for both interval losses, the continuation test and the quotient loss."
    )


def graph_regression():
    """Brute force mixed-sign examples, including nine vertices in a clique."""
    from itertools import combinations
    from random import Random
    from subprocess import check_output

    random = Random(41)
    cases = []
    answers = []
    for n in (2, 4, 9):
        for trial in range(32):
            size = n + 6
            lo = [random.randrange(7) for i in range(size)]
            hi = [x + random.randrange(8) for x in lo]
            graph = [0] * size
            for i, j in combinations(range(size), 2):
                if random.randrange(5) > 0:
                    graph[i] |= 1 << j
                    graph[j] |= 1 << i
            if trial % 4 == 0:
                for i in range(n):
                    lo[i], hi[i] = 2, 3
                    graph[i] |= ((1 << n) - 1) ^ (1 << i)
            if trial % 4 == 1:
                graph = [0] * size
            if trial % 4 == 2:
                graph = [((1 << size) - 1) ^ (1 << i) for i in range(size)]
                lo = hi = list(range(size))
            ans = any(
                max(lo[i] for i in subset) <= min(hi[i] for i in subset)
                and all(graph[i] & (1 << j) for i, j in combinations(subset, 2))
                for subset in combinations(range(size), n)
            )
            answers.append(int(ans))
            cases.append(f"{size} {n}")
            cases.extend(f"{lo[i]} {hi[i]} {graph[i]}" for i in range(size))
    results = check_output(
        [DATA.parent / "build" / "common_remainder", "--test-graphs"],
        text=True,
        input="\n".join(cases) + "\n",
    )
    assert list(map(int, results.split())) == answers
    print("All 96 synthetic graph and interval checks matched brute force.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    check_constants()
    grid_tree(122, 77, 115, 9, 1, probe=True)
    if args.binaries:
        graph_regression()
    check_search(args.binaries)
    check_branches(args.binaries)
    check_cuts(args.binaries)
