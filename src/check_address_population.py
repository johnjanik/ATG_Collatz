"""Independent small-shell census, selection checks and rational proof margins."""

import csv
import math
import random
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from io import StringIO
from itertools import combinations
from pathlib import Path

import address_pair_counts as pair
import address_population as ap
from check_shared import PL, PU, entropy, logs


def check_margins():
    lo, hi = logs(3)
    assert PL < 1 / hi < 1 / lo < PU
    theta = 2 * PL - Q(".7")
    eps = Q(".002767")
    beta = Q(".933472")
    sigma = Q(".79193428")
    assert (1 - entropy(theta, 0)) / 4 > eps
    assert Q("1.4") * hi - 2 < Q(".219")
    assert hi - 1 < Q(".585")
    assert Q(".47") - Q(".219") > Q(".25")
    # A record drop on a prefix of at most m/4 steps.
    z = (1 - 4 * Q(".078")) / lo
    assert z < Q(".435") and (1 - entropy(z, 0)) / 4 > Q(".00314")
    assert Q(".078") * 6 < Q(".47")
    assert Q(".219") + Q(".585") / 2 < Q(".512")
    assert Q(".47") - Q(".219") - Q(".585") / 4 > Q(".104")
    assert (1 + 4 * Q(".104")) / hi > Q(".89")
    assert Q(".25") * entropy(Q(".89"), 0) < Q(".126")
    # In the high-drop range four failures plus the maximum time left
    # after m steps cannot account for depth d. Affine on each piece.
    for d in (Q(".663"), Q(".74")):
        assert 3 * (d - Q(".585")) < Q(".47")
        assert 4 * (d - Q(".585")) + max(0, 1 - (d - Q(".219")) / Q(".585")) < d
    # Real intervals, equality of parity blocks, and the recovery case.
    assert Q(".47") * beta + Q(".35") < Q(".7888")
    assert Q(".512") * beta + Q(".126") + Q(".1") < Q(".704")
    assert Q(".585") + Q(".1") + (2 - lo) / 4 < Q(".7888")
    assert sigma - Q(".7888") - Q(".00138") > Q(".00175")
    assert eps - Q(".00138") > Q(".00138")
    assert sigma - Q(".78316") > Q(".00138")
    assert Q(".79125") < sigma - Q(".000684")
    assert 6 ** (5 * 5) > 2**40
    # The packing argument is uniform even for adversarial selections.
    height = Q(".07") * Q(".949956") + Q(".93") * beta - Q(".294") * Q(".48807")
    assert height == Q(".7911333")
    assert beta * Q(".74") == Q(".69076928")
    assert max(Q(".69"), beta * Q(".604")) <= beta * Q(".74")
    assert max(Q(".69") + Q(".00015"), beta * Q(".74") + Q(".0003")) + Q(".1") < height
    assert sigma - height == Q(".00080098")
    # Common populations and repeated partners across selections.
    t, frac = Q(".04375"), Q(".875")
    assert frac * entropy(t / frac, 0) - Q(".235") * entropy(t / Q(".235"), 1) > Q(
        ".08765"
    )
    assert entropy(Q(".05"), 0) - Q(".1988") > Q(".08759") > 2 * t
    assert entropy(Q(".05"), 1) - Q(".08765") < Q(".1988")
    assert (1 - entropy(2 * PU - Q(".7"), 0)) / 4 < Q(".00314")
    assert Q(".25") - eps + Q(".00138") + 2 * t < Q(".33612")
    assert sigma - Q(".00138") - Q(".6888") - 2 * t > Q(".01425")
    # Tilted agreements when all selected letters are outside the block.
    t = Q(".05")
    assert frac * entropy(t / frac, 0) - Q(".237") * entropy(t / Q(".237"), 1) > Q(
        ".10032"
    )
    assert Q(".35") * (1 - entropy(theta, 0)) > Q(".003874")
    assert (1 - entropy(2 * PU - Q(".7"), 0)) < Q(".011070")

    # Upper agreement tail, using the determining continuation prefix.
    def ball(c):
        return Q(".61") * entropy(c / Q(".61"), 1) + c * hi

    assert Q("1.4") * hi - 1 < Q("1.22")
    assert ball(Q(".075")) < Q(".446921") < sigma - Q(".33612")
    assert ball(Q(".068")) < Q(".41544")
    assert t * logs(1 - Q(".068") / frac)[1] < -Q(".00583")
    assert Q(".35") + max(Q(".41544"), Q(".446921") - Q(".00583")) - sigma < -Q(
        ".00084"
    )
    print("Rational bounds on rate, recovery, clustering and separation passed.")


def file_rows(name):
    with open(ap.OUTPUT / f"{name}.csv") as f:
        return list(csv.DictReader(f))


def read(k):
    return file_rows("address_population_" + k)


@lru_cache(None)
def cuts(m):
    # Independent cutoffs. Compute powers exactly, including negative heights.
    d = 69 * m // 100
    t, sigma = 2 * m - d, 62 * m // 100
    floor = [0]
    for i in range(1, 4 * m + 1):
        j = max(0, 50 * i - (37 * m if i > 2 * m else 0))
        floor.append(next(w for w in range(i + 1) if 3 ** (50 * w) >= 1 << j))
    k = next(w for w in range(2 * m + 1) if 3 ** (7 * m + 5 * w) >= 1 << (20 * m))
    return d, t, sigma, floor, k


def direct(m, n):
    d, t, sig, floor, k = cuts(m)
    x = n
    states = [x]
    counts = [0]
    for i in range(1, 4 * m + 1):
        bit = x % 2
        x = (x + bit * (2 * x + 1)) // 2
        states.append(x)
        counts.append(counts[-1] + bit)
        if i <= 2 * m and counts[i] < floor[i]:
            return
    u, v, w = counts[t], counts[2 * m], counts[sig]
    if 5 * v >= 7 * m:
        return
    ok = counts[-1] - v >= k
    H = ok and all(counts[i] >= floor[i] for i in range(2 * m, 4 * m + 1))
    valid = H and 3 ** (500 * u) <= 2 ** (500 * t + 147 * m)
    j = next(h for h in range(41) if 3**h * (1 << (m + sig)) >= 3 ** (w + u))
    key = states[t] % (1 << d) * 64**3 + w * 64**2 + u * 64 + v
    lo = sum((states[2 * m + 2 * i] % 2) << i for i in range(m))
    hi = sum((states[2 * m + 2 * i + 1] % 2) << i for i in range(m))
    return ok, H, valid, key, (n, states[sig] % 3**j, lo, hi, x), states, counts


def literal(m, group):
    hits = unique = 0
    for U in combinations(range(m), (m + 19) // 20):
        words = defaultdict(list)
        for _, addr, lo, hi, _ in group:
            words[tuple((lo >> i & 1, hi >> i & 1) for i in U)].append(addr)
        for a in words.values():
            if len(set(a)) >= 3:
                hits += len(a)
                unique += len(set(a))
    return hits, unique


def check_orbits():
    small = (8, 10, 12, 14, 16, 20)
    with tempfile.TemporaryDirectory() as temp:
        raw = Path(temp) / "tiny"
        ap.scan(small, raw)
        result = ap.tabulate(raw)
    bins = {(m, j, x): tuple(v) for m, j, x, *v in result["bins"]}
    for row in result["shells"]:
        m = row[0]
        hist = Counter()
        count = Counter()
        groups = defaultdict(list)
        k = cuts(m)[-1]
        for n in range(1 << m, 2 << m):
            vals = direct(m, n)
            if not vals:
                continue
            B, H, valid, key, w, states, odd = vals
            count.update([0])
            if B:
                count[1] += 1
            if H:
                count[2] += 1
            if valid:
                count[3] += 1
                groups[key].append(w)
            for j in range(8):
                i = 2 * m + 2 * m * j // 8
                l = 2 * m * (j + 1) // 8 - 2 * m * j // 8
                viable = odd[i] - odd[2 * m] + 4 * m - i >= k
                for r, z in enumerate([True, B, H, viable]):
                    hist[j, states[i] % (1 << l), r] += int(z)
        assert row[2:6] == [count[i] for i in range(4)]
        for (a, j, x), v in bins.items():
            if a == m:
                assert v == tuple(hist[j, x, r] for r in range(4))
        desired = sum(literal(m, g)[0] for g in groups.values() if len(g) >= 3)
        assert desired == next(
            x[5] for x in result["screens"] if x[0] == m and x[1] == "coarse"
        )
    # Nonempty cases with repeated addresses and overlapping lists.
    rng = random.Random(2040)
    for m in (12, 20, 24, 38, 40):
        for n in range(3, 11):
            g = [
                (i, i % 5, rng.randrange(1 << m), rng.randrange(1 << m), i)
                for i in range(n)
            ]
            assert ap.screen(m, g)[:2] == literal(m, g)
            same = [(i, i % 5, 4, 8, i) for i in range(n)]
            assert ap.screen(m, same)[:2] == literal(m, same)
    print(
        "Every start on six smaller shells and explicit selection enumeration passed."
    )


def check_data():
    cells = defaultdict(list)
    for row in read("bins"):
        m, j, x, s, b, h, v = map(int, row.values())
        a = cells[m, j]
        assert x == len(a) and 0 <= h <= b <= v <= s
        a.append((s, b, h, v))
    df = {(int(r["m"]), int(r["block"])): r for r in read("dispersion")}
    stats = {}
    logs_by = defaultdict(list)
    for r in read("blocks"):
        m, j = int(r["m"]), int(r["block"])
        pop = r["set"]
        idx = "SBH".index(pop)
        q = 1 << int(r["length"])
        assert len(cells[m, j]) == q and int(r["start"]) == 2 * m + 2 * m * j // 8
        a = [x[idx] for x in cells[m, j]]
        n = sum(a)
        T = sum(x * x for x in a)
        assert (n, T, max(a)) == tuple(int(r[v]) for v in ("total", "squares", "peak"))
        K = Q(q * T, n * n)
        F = n * (K - 1) / (q - 1)
        for x, col in ((K, "K"), (F, "F"), (Q(q * max(a), n), "max_ratio")):
            assert math.isclose(float(x), float(r[col]), rel_tol=1e-13)
        logs_by[m, pop].append(math.log2(K))
        stats[m, j, pop] = F
        if pop == "S":
            z = df[m, j]
            y = [w[3] for w in cells[m, j]]

            def center(p):
                total = sum(p)
                return [len(p) * x - total for x in p]

            A, B = center(y), center([x - u for x, u in zip(a, y)])
            assert sum(y) == int(z["viable"]) and n - sum(y) == int(z["blocked"])
            assert sum(x * x for x in A) == q * int(z["Vviable"])
            assert sum(x * x for x in B) == q * int(z["Vblocked"])
            assert 2 * sum(x * y for x, y in zip(A, B)) == q * int(z["cross"])
            assert q * T - n * n == sum(
                int(z[k]) for k in ("Vviable", "Vblocked", "cross")
            )
    shells = {int(r["m"]): r for r in read("shells")}
    assert tuple(shells) == ap.SHELLS
    for m, r in shells.items():
        k = cuts(m)[-1]
        assert k == int(r["k"])
        fair = 2 ** (2 * m) - sum(math.comb(2 * m, i) for i in range(k))
        assert int(r["fair_numerator"]) == fair and int(r["fair_denominator"]) == 2 ** (
            2 * m
        )
        assert math.isclose(
            float(r["ratio_to_fair"]), int(r["B"]) * 2 ** (2 * m) / (int(r["N"]) * fair)
        )
        assert 6 ** int(math.log2(m) ** 2) > 2**m
        for index, (p, n) in enumerate(zip("SBH", ("N", "B", "H"))):
            assert all(
                sum(x[index] for x in cells[m, j]) == int(r[n]) for j in range(8)
            )
            assert len(logs_by[m, p]) == 8
            assert math.isclose(
                sum(logs_by[m, p]) / (2 * m), float(r["G_" + p]), rel_tol=1e-13
            )
    for name, cols, orig in [
        ("four_block_shells", ("survive_m", "N", "B"), ("H1", "low2", "low_heavy")),
        ("quotient_rectangles", ("N", "H"), ("N", "H")),
        ("entrance_shells", ("N", "H"), ("N", "H")),
    ]:
        for r in file_rows(name):
            m = int(r["m"])
            if m in shells:
                assert all(r[c] == shells[m][q] for q, c in zip(cols, orig))
    print("All published block sums, centered products and prior shell totals passed.")
    return shells, stats


def check_witnesses():
    refined = defaultdict(list)
    for line in read("refined"):
        m, key, n, *r = map(int, line.values())
        z = direct(m, n)
        assert z[2] and z[3] == key and z[4] == (n, *r)
        refined[m, key].append(z[4])
    for r in read("examples"):
        m, key = int(r["m"]), int(r["key"])
        g = []
        for i, c in enumerate(("first", "second", "third"), 1):
            z = direct(m, int(r[c]))
            assert z[2] and z[3] == key and z[4][1] == int(r[f"R{i}"])
            g.append(z[4])
        assert literal(m, g)[0] == 3 * int(r["shared_choices"])
    for a in read("partners"):
        m = int(a["m"])
        profile = defaultdict(set)
        groups = 0
        for (t, key), g in refined.items():
            if t != m:
                continue
            groups += 1
            assert len(g) == len({x[1] for x in g}) == 3
            words = [[(x[2] >> i & 1, x[3] >> i & 1) for i in range(m)] for x in g]
            hist = [tuple(sorted(row)) for row in words]
            assert len(set(hist)) == 1
            for U in combinations(range(m), (m + 19) // 20):
                lists = {tuple(row[i] for i in U) for row in words}
                if len(lists) == 1:
                    profile[key % 64**3, hist[0], U, lists.pop()].add(key // 64**3)
        assert [
            groups,
            3 * groups,
            sum(map(len, profile.values())),
            sum(math.comb(len(x), 2) for x in profile.values()),
        ] == list(map(int, list(a.values())[1:]))
        assert int(a["two_sides"]) == 0
    print("All refined witnesses, exact endpoints and absence of a second side passed.")


def forecasts(shells, stats):
    levels = {(int(r["m"]), r["refinement"]): r for r in read("screens")}
    for (m, _), r in levels.items():
        assert math.isclose(
            float(r["passing_fraction"]),
            int(r["selected_starts"]) / (int(r["choices"]) * int(shells[m]["H"])),
        )
    p = ap.SHELLS[-5:]
    pooled = (38, 40)
    H = sum(int(shells[m]["H"]) * math.comb(m, 2) for m in pooled)
    coarse = sum(int(levels[m, "coarse"]["selected_starts"]) for m in pooled)
    refined = sum(int(levels[m, "refined"]["selected_starts"]) for m in pooled)
    guess = sum(float(levels[m, "coarse"]["forecast"]) for m in pooled)
    checks = [
        all(float(shells[m]["G_S"]) < 0.001 for m in p),
        sum(
            stats[m, 6, "S"] + stats[m, 7, "S"] > stats[m, 0, "S"] + stats[m, 1, "S"]
            for m in p
        )
        >= 4,
        all(float(shells[m]["G_H"]) > 0.011070 for m in p),
        all(abs(float(shells[m]["ratio_to_fair"]) - 1) < 0.01 for m in pooled),
        0 < 100 * coarse < H and 10 * refined < coarse,
        coarse > guess > 0,
    ]
    print("Preregistered comparisons", checks)
    print("Pooled", coarse, refined, H, guess, coarse / H, coarse / guess)
    assert all(checks)


def check_pairs():
    sizes = (8, 12, 16, 20)
    raw = pair.census(sizes)
    fresh = {}
    for r in csv.DictReader(StringIO(raw)):
        m, j, L, a, *values = map(int, r.values())
        fresh[m, j, a] = tuple(values)
    for m in sizes:
        k = cuts(m)[-1]
        cells = defaultdict(list)
        for n in range(1 << m, 2 << m):
            z = direct(m, n)
            if not z:
                continue
            B, _, _, _, (_, _, lo, hi, end), states, odd = z
            for j in range(8):
                i = 2 * m + j * m // 4
                if odd[i] - odd[2 * m] + 4 * m - i >= k:
                    cells[j, states[i] % (1 << (m // 4))].append((n, end, lo, hi, B))
        expected = defaultdict(lambda: [0] * 4)
        cutoff = int(2 ** (0.47 * m))
        assert cutoff**100 <= 2 ** (47 * m) < (cutoff + 1) ** 100
        for (j, _), rows in cells.items():
            inside = set(range(j * m // 4, (j + 1) * m // 4))
            mask = sum(
                1 << i for i in range(m) if inside.isdisjoint([2 * i, 2 * i + 1])
            )
            for (x, z, p, q, h), (y, v, r, s, g) in combinations(rows, 2):
                hits = (mask & ~((p ^ r) | (q ^ s))).bit_count()
                far = abs(x - y) > cutoff and abs(z - v) ** 4 > 2**m
                a = expected[j, hits]
                a[0] += 2
                a[1] += 2 * (h and g)
                a[2] += 2 * far
                a[3] += 2 * (h and g and far)
        for (size, j, a), vals in fresh.items():
            if size == m:
                assert vals == tuple(expected[j, a])
    bins = defaultdict(lambda: [0, 0])
    for r in read("bins"):
        m, j, x, s, b, h, v = map(int, r.values())
        bins[m, j][0] += v * (v - 1)
        bins[m, j][1] += b * (b - 1)
    agg = defaultdict(lambda: [0, 0])
    seen = set()
    for r in read("pairs"):
        m, j, L, a, p, h, f, g = map(int, r.values())
        assert L == m - len({i // 2 for i in range(j * m // 4, (j + 1) * m // 4)})
        assert 0 <= a <= L and (m, j, a) not in seen
        seen.add((m, j, a))
        assert 0 <= g <= f <= p and g <= h <= p and h - g <= p - f
        if 5 * a >= 4 * m:
            assert f == 0
        assert all(v % 2 == 0 for v in (p, h, f, g))
        if m == 20:
            assert fresh[m, j, a] == (p, h, f, g)
        agg[m, j][0] += p
        agg[m, j][1] += h
        b = (m + 19) // 20
        assert (
            math.comb(L, a) * math.comb(a, b)
            == math.comb(L, b) * math.comb(L - b, a - b)
            if a >= b
            else math.comb(a, b) == 0
        )
    assert set(agg) == {(m, j) for m in (20, 24, 28) for j in range(8)}
    assert len(seen) == 8 * (18 + 22 + 25)
    assert all(v == bins[k] for k, v in agg.items())
    print("Distant pairs, complete outside letters and independent pair sums passed.")


if __name__ == "__main__":
    check_margins()
    check_orbits()
    check_witnesses()
    forecasts(*check_data())
    check_pairs()
