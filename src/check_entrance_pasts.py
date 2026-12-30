"""Independent residue, address, orientation and calibration checks."""

import csv
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

from check_shared import PL, PU, entropy
from entrance_pasts import POOL, SHELLS, TRIALS, depths, quads, read, totals
from entrance_shells import EXAMPLES, SHELL_TABLE, SIDES, compare, thresholds
from joint_selections import DATA, ROOT


def move(x):
    return (3 * x + 1 if x % 2 else x) // 2


def future(m, v, x):
    lower = thresholds(m)
    a = b = w = 0
    for i in range(2 * m):
        bit = x % 2
        w += bit
        if v + w < lower[2 * m + i + 1]:
            return None
        if i % 2:
            b |= bit << (i // 2)
        else:
            a |= bit << (i // 2)
        x = move(x)
    if 3 ** (5 * w + 7 * m) < 2 ** (20 * m):
        return None
    return x, a, b


def reference_count(rows, m):
    # Static inclusion-exclusion over terminal incidences. Count the
    # strictly matched tables by a separate pass over all four letters.
    chosen = (m + 19) // 20
    sides = blocked = tickets = hist = full = matrices = 0
    for indices in combinations(range(m), chosen):
        parts = defaultdict(lambda: defaultdict(list))
        for z, a, b, r, *_ in rows:
            word = bytes(((a >> i) & 1) + 2 * ((b >> i) & 1) for i in range(m))
            parts[tuple(word[i] for i in indices)][r].append((z, word))
        for suffixes in parts.values():
            degree, joint, by = Counter(), Counter(), []
            e = 0
            for group in suffixes.values():
                for (x, a), (y, b) in combinations(group, 2):
                    e += 1
                    degree[x] += 1
                    if x != y:
                        degree[y] += 1
                        joint[min(x, y), max(x, y)] += 1
                    if sorted(a) == sorted(b):
                        by.append((x, y, a, b))
            sides += 2 * e
            bad = sum(comb(t, 2) for t in degree.values()) - sum(
                comb(t, 2) for t in joint.values()
            )
            tickets += 8 * (comb(e, 2) - bad)
            blocked += 8 * bad
            for (x, y, a, b), (z, w, c, d) in combinations(by, 2):
                if {x, y} & {z, w}:
                    continue
                same = sorted(a) == sorted(c)
                hist += 8 * same
                tables = [Counter(zip(i, j)) for i, j in product([a, b], [c, d])]
                if all(s == tables[0] for s in tables):
                    matrices += 8
                    full += 8 * same
    return len(rows), sides, tickets, hist, full, blocked, matrices


def rank_sets(t, u, bounds):
    # Generate past words forward. At depth h, the h highest odd
    # positions determine the terminal residue modulo 3^h.
    sets = [{0}] + [set() for _ in range(u)]

    def rec(i, ones):
        if i == t:
            c = 0
            for h, j in enumerate(ones[::-1], 1):
                c += 3 ** (h - 1) * 2**j
                sets[h].add(c * pow(2, -t, 3**h) % 3**h)
            return
        if len(ones) >= bounds[i + 1] and len(ones) + t - i - 1 >= u:
            rec(i + 1, ones)
        if len(ones) < u:
            rec(i + 1, ones + [i])

    rec(0, [])
    return sets


def small(m, D):
    d = 69 * m // 100
    t = 2 * m - d
    bounds = thresholds(m)
    u = bounds[t]
    levels = rank_sets(t, u, bounds)
    rows = defaultdict(list)
    scale = F(3**u, 2**t)
    lo = (1 << m) * scale
    hi = (2 * (1 << m) - 1 + F(u, 3)) * scale
    for x in range(int(lo) + int(lo != int(lo)), int(hi) + 1):
        y, v = x, u
        for i in range(t + 1, 2 * m + 1):
            v += y % 2
            if v < bounds[i]:
                break
            y = move(y)
        else:
            if 5 * v >= 7 * m:
                continue
            r = future(m, v, y)
            if r:
                h = max(k for k, s in enumerate(levels) if x % 3**k in s)
                rows[v].append((*r, x % 2**d, x, h))
    for v, records in rows.items():
        for h in range(u + 1):
            check_level(
                D[m, v][h], reference_count([x for x in records if x[-1] >= h], m)
            )


def check_level(entry, stats):
    actual = tuple(
        entry[k]
        for k in [
            "entrances",
            "sides",
            "tickets",
            "histogram",
            "full",
            "blocked",
            "tables",
        ]
    )
    assert stats == actual, (entry, stats)


def forward(m, D):
    # Both first steps must be odd. Run every such start with genuine
    # shell boundary, without using the reverse search or real envelope.
    d = 69 * m // 100
    t = 2 * m - d
    bounds = thresholds(m)
    u = bounds[t]
    out = defaultdict(dict)
    for n in range((1 << m) + 3, 2 << m, 4):
        y, v = (9 * n + 5) // 4, 2
        for i in range(3, 2 * m + 1):
            v += y % 2
            if v < bounds[i] or (i <= t and v > u):
                break
            y = move(y)
            if i == t:
                x = y
        else:
            if 5 * v >= 7 * m:
                continue
            r = future(m, v, y)
            if r:
                assert x not in out[v]
                out[v][x] = (*r, x % 2**d, x, 1)
    for v in range(bounds[2 * m], (7 * m + 4) // 5):
        cell = D[m, v][u + 1]
        assert cell["outside"] == cell["multiple"] == 0
        assert cell["starts"] == cell["entrances"]
        check_level(cell, reference_count(out[v].values(), m))
    return out


def phases(all_g):
    totals_by_v = defaultdict(list)
    actual = set()
    for m, v, x, z, a, b, bits in (
        r.values() for r in read(DATA / "entrance_last.csv")
    ):
        d = 69 * m // 100
        t = 2 * m - d
        u = thresholds(m)[t]
        y = x
        for _ in range(d):
            y = move(y)
        assert future(m, v, y) == (z, a, b)

        # Make all three lifts of the endpoint. Check the entire
        # ternary residue at once by backward iteration on the lift.
        def possible(y, i, w):
            if i < w or 3**w < 2**i:
                return False
            if i == 0:
                return True
            return possible(2 * y, i - 1, w) or (
                y % 3 == 2 and possible((2 * y - 1) // 3, i - 1, w - 1)
            )

        labels = [
            (-(2**t) * j) % 3 for j in range(3) if possible(x + j * 3 ** (u - 1), t, u)
        ]
        assert sum(1 << l for l in labels) == bits
        if bits & 1:
            actual.add((m, v, x))
        totals_by_v[m, v].append((z, a, b, x % 2**d, x, bits))
    assert actual == all_g
    assignments = Counter()
    live = []
    for (m, v), rows in totals_by_v.items():
        for x, y, z, w, n in quads(rows, m):
            for left, right in [((x, y), (z, w)), ((z, w), (x, y))]:
                for p, q in product([left, left[::-1]], [right, right[::-1]]):
                    labs = [[k for k in range(3) if 2**k & r[-1]] for r in p + q]
                    for labels in product(*labs):
                        assignments[labels] += n // 8
            if all(row[-1] & 1 for row in (x, y, z, w)):
                live.append([m, v, n, x[4], y[4], z[4], w[4]])
    assert live == [list(r.values()) for r in read(DATA / "entrance_live.csv")]
    for row in read(DATA / "entrance_phases.csv"):
        a, b, c, d, n = row.values()
        assert assignments[a, b, c, d] == n
    assert sum(assignments.values()) == 26360


def mergers():
    from io import StringIO

    saved = list(read(DATA / "entrance_mergers.csv"))
    for horizon in (34, 42, 50):
        run = subprocess.run(
            [ROOT / "build/entrance_mergers", str(horizon)],
            text=True,
            check=True,
            capture_output=True,
        )
        if horizon == 50:
            assert run.stderr.splitlines()[1:] == [
                "27 85044",
                "155 210639",
                "251 6317483",
            ]
        for s, row in zip(
            saved[: horizon + 1], csv.DictReader(StringIO(run.stdout)), strict=True
        ):
            assert all(s[k] == int(v) for k, v in row.items() if k != "visited")
    assert sum(r["addresses"] for r in saved) == 6613166
    assert [(r["time"], r["addresses"]) for r in saved[:35] if r["addresses"]] == [
        (34, 5)
    ]
    for r in saved:
        t, n = r["time"], r["least"]
        if n:
            x, y = n, n + 4
            a = b = 0
            for j in range(1, t + 1):
                a += x % 2
                b += y % 2
                x, y = move(x), move(y)
                assert 3 ** min(a, b) >= 2**j
                assert (x == y and a == b) == (j == t)
    # Sharp error-difference inequality by placing the odd steps.
    for t, limit in [(31, F("3.960")), (50, F("6.845"))]:
        best = max(
            sum(
                F(2 ** min((3**i).bit_length() - 1, t - u + i) - 2**i, 3 ** (i + 1))
                for i in range(u)
            )
            for u in range(t + 1)
            if 3**u >= 2**t
        )
        assert best < limit


def new_shells():
    pairs = defaultdict(list)
    for m, i, j in (r.values() for r in read(SIDES)):
        pairs[m].append((i, j))
    with SHELL_TABLE.open() as f:
        table = {(int(r["m"]), r["population"]): r for r in csv.DictReader(f)}
    witnesses = []
    for m, sp in pairs.items():
        assert sp == sorted(set(sp))
        results, found = compare(m, sp)
        for key, r in results.items():
            s = table[m, key]
            assert len(sp) == int(s["unordered_sides"])
            assert all(
                int(s[k]) == r[k]
                for k in ["live", "tickets", "trace", "binary", "full", "grids"]
            )
        assert results["support"]["tickets"] > 0 and not results["support"]["full"]
        witnesses.extend(found)
    assert witnesses == [list(r.values()) for r in read(EXAMPLES)]


def higher_test():
    # Check the four complete middle-integer configurations by going
    # backwards from each Y and making the entire product of the two
    # sets of sides again. No feature basis is used for table equality.
    from entrance_pasts import higher_weights

    def invert(y, i, w, t, u):
        if w < u or w - u > i - t or 3**w < 2**i:
            return
        if i == t:
            yield y
            return
        yield from invert(2 * y, i - 1, w, t, u)
        if y % 3 == 2:
            yield from invert((2 * y - 1) // 3, i - 1, w - 1, t, u)

    def occupation(x, t, u, m):
        # Explicit reverse states up to all possible earlier cuts.
        states = {(x, u)}
        rank = 0
        for i in range(t, 0, -1):
            prev = set()
            for y, w in states:
                prev.add((2 * y, w))
                if y % 3 == 2:
                    prev.add(((2 * y - 1) // 3, w - 1))
            states = {(y, w) for y, w in prev if 0 <= w < i and 3**w >= 2 ** (i - 1)}
            for y, w in states:
                rank = max(rank, u - w)
        if any(1 << m <= y < 2 << m for y, w in states):
            return u + 1
        return rank

    families = defaultdict(set)
    profile = Counter()
    totals = Counter()
    for r in read(DATA / "entrance_higher_witnesses.csv"):
        m, u, v, b, *xs = r.values()
        d = 69 * m // 100
        t = 2 * m - d
        assert len(set(xs)) == 4
        ys, ends, words, ranks = [], [], [], []
        for x in xs:
            y = x
            for _ in range(d):
                y = move(y)
            ys.append(y)
            z, a, c = future(m, v, y)
            ends.append(z)
            words.append(bytes(((a >> i) & 1) + 2 * ((c >> i) & 1) for i in range(m)))
            ranks.append(occupation(x, t, u, m))
        assert set(ends[:2]).isdisjoint(ends[2:])
        assert len({bytes(sorted(w)) for w in words}) == 1
        assert (
            len(
                {
                    tuple(sorted(Counter(zip(l, r)).items()))
                    for l, r in product(words[:2], words[2:])
                }
            )
            == 1
        )
        assert b == 8 * sum(len(set(col)) == 1 for col in zip(*words))
        key = m, u, v, tuple(ys)
        assert tuple(xs) not in families[key]
        families[key].add(tuple(xs))
        totals[m, u, v] += b
        for h in range(u + 2):
            profile[m, u, v, h, sum(k >= h for k in ranks)] += b
    assert len(families) == 4 and sum(map(len, families.values())) == 19
    assert sum(totals.values()) == 280
    shift_counts = []
    for (m, u, v, ys), witnesses in families.items():
        d = 69 * m // 100
        t = 2 * m - d
        sides = []
        for i in [0, 2]:
            left, right = ys[i : i + 2]
            delta, rem = divmod((right - left) * 2**d, 3 ** (v - u))
            assert rem == 0

            def inside(x, m=m, t=t, u=u):
                return 2**m <= F(x * 2**t, 3**u) <= (2 << m) - 1 + F(u, 3)

            part = {
                (x, x + delta)
                for x in invert(left, 2 * m, v, t, u)
                if inside(x) and inside(x + delta)
            }
            assert all(
                (z - x) % 2**d == 0 and z in set(invert(right, 2 * m, v, t, u))
                for x, z in part
            )
            sides.append(part)
        assert {a + b for a, b in product(*sides)} == witnesses
        assert any(all(not (x % 3 and z % 3) for x, z in side) for side in sides)
        # Change just the excluded residues, keeping each side's entire
        # set of relative shifts fixed. This is an exploratory reference law.
        choices = []
        for side in sides:
            choices.append(
                [
                    sum(bool((x + r) % 3 and (z + r) % 3) for x, z in side)
                    for r in range(3)
                ]
            )
        yy = [future(m, v, y) for y in ys]
        shared = sum(
            len({((a >> i) & 1, (c >> i) & 1) for _, a, c in yy}) == 1 for i in range(m)
        )
        shift_counts.append([8 * shared * i * j for i, j in product(*choices)])
    assert sorted(c.count(0) for c in shift_counts) == [3, 6, 6, 6]
    assert [sum(c[j] for c in shift_counts) for j in [0, 4, 8]] == [0, 80, 80]
    shift_law = Counter(map(sum, product(*shift_counts)))
    assert shift_law[0] == 648 and sum(shift_law.values()) == 9**4
    assert sum(t * n for t, n in shift_law.items()) == 424 * 9**3
    rows = list(read(DATA / "entrance_higher.csv"))
    expected = {
        (m, u, v, h)
        for m, u in higher_weights()
        for v in range(2 * m)
        if 3**v >= 2 ** (2 * m) and 5 * v < 7 * m
        for h in range(u + 2)
    }
    assert len(rows) == len(expected)
    for row in rows:
        m, t, u, v, h, _n, hist, full, *ks = row.values()
        expected.remove((m, u, v, h))
        assert t == 2 * m - 69 * m // 100
        assert sum(ks) == totals[m, u, v] and hist >= full == ks[4]
        assert ks == [profile[m, u, v, h, i] for i in range(5)]
    assert sum(r["histogram"] for r in rows if not r["h"]) == 51254204496
    assert sum(r["entrances"] for r in rows if not r["h"]) == 1262601
    print(
        "Higher weights, all 19 rectangles, four middle configurations and every reverse rank passed"
    )


def plateau_test():
    # The cyclic calculation ignores the survival floor. Compare it with
    # the separate space-time recursion where the floor is inactive.
    floor = list(read(DATA / "entrance_plateau.csv"))
    cycle = list(read(DATA / "entrance_cycle.csv"))
    assert [r for r in floor if r["relaxed"] == r["h"] and r["closed"]] == cycle[:14]
    assert list(cycle[-1].values()) == [17, 1, 17, 3**18, 22, 15, 78148636]
    assert 3**17 <= 2**27
    assert F(17, 22) * (F("1.31") * (1 - PU) - F(".293") * PU) > F(".23075")
    assert F(17, 22) * F("1.31") * (1 - PU) > F(".37359")

    # Independent small cases. Grow the feasible residues from the terminal
    # layer by taking the union over compositions of the reverse gaps.
    for row in floor:
        h, closed, relaxed, mod, cost, _bad, least = row.values()
        if h > 5:
            continue
        live = {1, 2} if closed else {0}
        by = [live] * (cost + 1)
        q = 3 if closed else 1
        for i in reversed(range(h)):
            q *= 3
            prev = [set() for _ in by]
            for e in range(cost + 1):
                if 3**i * 2**relaxed > 2 ** (i + e) * 3**relaxed:
                    continue
                for gap in range(cost - e + 1):
                    k = pow(2 ** (gap + 1), -1, q)
                    prev[e].update((3 * r + 1) * k % q for r in by[e + gap])
            by = prev
        assert q == mod and len(by[0]) == 2 * mod // 3

        # Re-run the minimum-cost test from the worst representative.
        def possible(x, i, e, relaxed=relaxed, h=h, closed=closed, cost=cost):
            if 3**i * 2**relaxed > 2 ** (i + e) * 3**relaxed:
                return False
            if i == h:
                return not closed or x % 3 != 0
            return any(
                possible((2 ** (j + 1) * x - 1) // 3, i + 1, e + j)
                for j in range(cost - e)
                if (2 ** (j + 1) * x - 1) % 3 == 0
            )

        assert not possible(least, 0, 0)
    assert any(list(r.values()) == [3, 0, 1, 27, 6, 1, 25] for r in floor)
    print(
        "Unit cycles, reverse height budgets and independent short-block costs passed"
    )


def constants():
    sigma, beta, H = F(".79193428"), F(".933472"), F("1.977861")
    assert PL < PU
    g = sigma - H / 20 - F(".69")
    g0 = sigma - H / 20 - F(".69") * entropy(PL, 0)
    assert g == F(".00304123")
    assert g0 > F(".0375719")
    assert g - F(".002") * 19 * beta / 20 > F(".00126")
    assert g0 - F(".020") * 19 * beta / 20 > F(".0198")
    assert F(4, 3) * F(".603") < F("1.31")


def check():
    constants()
    D = depths()
    assert set(D) == {
        (m, v)
        for m in SHELLS
        for v in range(2 * m)
        if 3**v >= 2 ** (2 * m) and 5 * v < 7 * m
    }
    for cell in D.values():
        u = cell[0]["u"]
        assert list(cell) == list(range(u + 2))
        for h, row in cell.items():
            assert row["full"] <= row["histogram"] <= row["tickets"]
            assert row["full"] == row["tables"] == 0
            assert all(
                row[k] % 8 == 0
                for k in ["tickets", "blocked", "histogram", "full", "tables"]
            )
            if h:
                assert all(
                    row[k] <= cell[h - 1][k]
                    for k in [
                        "entrances",
                        "tickets",
                        "sides",
                        "blocked",
                        "histogram",
                        "full",
                        "tables",
                    ]
                )
    for m in range(12, 16):
        small(m, D)
    print("Small ambient strata, all reverse depths, independent incidence sums passed")
    all_g = set()
    for m in SHELLS:
        entrances = forward(m, D)
        if m in POOL:
            all_g.update((m, v, x) for v, rows in entrances.items() for x in rows)
    phases(all_g)
    cells = [c for (m, _), c in D.items() if m in POOL]
    n, g, r, i, f, s, a = totals(cells)
    b = totals(cells, lambda u: u // 2)[-1]
    assert (n, g, r, i, f, s) == (617236, 1107, 44230246739264, 135968880, 0, 224)
    assert a / 2 < s < b < a and 10**6 * s < r
    print(
        "All forward genuine shells, trit lifts, joint profiles and calibration passed"
    )
    with (DATA / "entrance_simulation.csv").open() as stream:
        rows = list(csv.DictReader(stream))
        for model, target in [("ambient", 1230), ("half", 1264)]:
            dist = {
                int(r["tickets"]): int(r["trials"])
                for r in rows
                if r["population"] == model
            }
            assert sum(dist.values()) == TRIALS
            assert sum(n for t, n in dist.items() if t <= 224) == target
    higher_test()
    plateau_test()
    mergers()
    new_shells()
    print("Merger horizons, saved sides, full tables and new-shell witnesses passed")


if __name__ == "__main__":
    check()
