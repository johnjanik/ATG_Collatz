"""Verify conserved forms from whole-word links and check the proof margins."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, groupby, product
from math import ceil, comb, gcd

from check_increments import read
from check_pair_transfer import local_link
from check_rectangle_pairs import pieces, raw_tables
from check_seven_returns import prune
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from rectangle_pairs import PIECES, TESTS
from triple_forms import HEADER, LIMITS


def literal_keys(raw, a, b, n):
    # Start with the whole-word comparisons. Prune a triple from its
    # original joint table, independently of the pair intersection filter.
    single = [(y, t, c) for y, t, c in raw if 2 * len(y) * len(prune(t, a, b)) >= n]
    for (y, t, c), (z, u, d), (w, v, e) in combinations(single, 3):
        both = y & z & w
        k = 2 * len(both)
        if k < 4:
            continue
        common = t & u & v
        if k * len(common) < n:
            continue
        tail = prune(common, a, b)
        if n <= k * len(tail) < 2 * n:
            links, gaps = zip(*sorted((c, d, e), key=lambda s: (s[1], s[0])))
            assert len(set(gaps)) == 3
            yield both, tail, links, gaps


def rank(rows):
    matrix = [list(r) for r in rows]
    pivot = 0
    for col in range(3):
        for i in range(pivot, len(matrix)):
            if matrix[i][col]:
                matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
                break
        else:
            continue
        a = matrix[pivot]
        for i in range(pivot + 1, len(matrix)):
            b = matrix[i]
            matrix[i] = [a[col] * x - b[col] * y for x, y in zip(b, a)]
        pivot += 1
    return pivot


def equalities(keys, max_height):
    # Sort actual integer link forms modulo D. Since 6H G < D,
    # this is equivalent to equality of the signed remainder sums.
    data = []
    for coeffs in product(range(-max_height, max_height + 1), repeat=3):
        if sum(bool(a) for a in coeffs) < 2:
            continue
        h = max(map(abs, coeffs))
        a, b, c = coeffs
        for i, (_, _, (x, y, z), _) in enumerate(keys):
            val = a * x + b * y + c * z
            data.append((val % 3**33, i, h, coeffs, val))
    data.sort()
    pairs = defaultdict(set)
    for _, block in groupby(data, key=lambda r: r[0]):
        for (_, i, r, a, v), (_, j, s, b, w) in combinations(block, 2):
            if i == j:
                continue
            y, t, l, g = keys[i]
            yy, tt, ll, gg = keys[j]
            if y.isdisjoint(yy) or t.isdisjoint(tt) or not set(l).isdisjoint(ll):
                continue
            assert sum(x * z for x, z in zip(g, a)) == sum(x * z for x, z in zip(gg, b))
            pairs[i, j].add((max(r, s), a, b, v == w))
    return pairs


def witness(x, y):
    # All orientations of the first history's line, checked in coordinates.
    ax, tx, lx, gx = x
    ay, ty, ly, gy = y
    assert ax == ay == {2, 4}
    assert sorted(i * 30 + j for i, j in tx & ty) == [
        8,
        38,
        398,
        518,
        578,
        638,
        668,
        788,
        878,
    ]
    if lx[0] < ly[0]:
        tx, ty, lx, ly, gx, gy = ty, tx, ly, lx, gy, gx
    assert (len(tx), len(ty)) == (66, 97)
    assert gx == (158665288434, 221493788370, 388004882490)
    assert gy == (258087993765, 320916493701, 487427587821)
    assert {x - y for x, y in zip(lx, ly)} == {1011799790309376}
    assert {x - y for x, y in zip(gx, gy)} == {-99422705331}


def counts(keys, pairs, h):
    r = Counter()
    for (i, j), forms in pairs.items():
        edges = [(a, b, eq) for k, a, b, eq in forms if k <= h]
        if not edges:
            continue
        y, t, _, g = keys[i]
        z, u, _, f = keys[j]
        # Choose actual common levels, with four root orientations.
        c = len(y & z)
        cells = len(t & u)
        r["related_roots"] += 2 * c * cells
        if c < 2:
            continue
        val = 4 * comb(c, 2) * cells
        r["related_faces"] += val
        for size in {sum(bool(x) for x in a + b) for a, b, _ in edges}:
            r[{4: "two_two", 5: "two_three", 6: "three_three"}[size]] += val
        if any(eq for _, _, eq in edges):
            r["link_equal"] += val
        if not all(eq for _, _, eq in edges):
            r["proper_multiple"] += val
        if not set(g).isdisjoint(f):
            r["single_cross"] += val
        kind = "unbalanced"
        if all(a == b for a, b, _ in edges):
            normals = {a for a, _, _ in edges}
            kind = {
                1: "plane_two" if 0 in next(iter(normals)) else "plane_three",
                2: "line",
                3: "point",
            }[rank(normals)]
        r[kind] += val
        if h == 1 and len(keys) == 2881 and kind == "line":
            witness(keys[i], keys[j])
    return [r[k] for k in HEADER[6:]]


def lift_span():
    # Every slot agrees on the first axis. Bound the diameter of the
    # remaining links and find a common divisor from the local lists.
    t, k = 0, 33
    span, divisor = 0, 0
    for (length, weight, _), words in zip(PIECES, pieces(), strict=True):
        k -= weight
        if t:
            values = [local_link(x) for x in words]
            step = 3**k << t
            span += step * (max(values) - min(values))
            divisor = gcd(divisor, *(step * (x - values[0]) for x in values))
        t += length
    assert (t, k) == (52, 0)
    assert span == 15837768074042432 and divisor == 64
    assert 6 * max(LIMITS) * span < divisor * 3**33
    print("Link diameter", span, "common divisor", divisor)


def cases():
    base = iter(read("rectangle_pairs"))
    saved = iter(read("triple_forms"))
    assert LIMITS == (1, 2, 3)
    for history in (1, 2):
        raw = raw_tables(history)
        for a, b, n in TESTS:
            earlier = list(next(base))
            assert earlier[:4] == [history, a, b, n]
            keys = list(literal_keys(raw, a, b, n))
            assert len(keys) == earlier[7]
            matches = equalities(keys, 3)
            for h in LIMITS:
                data = [history, a, b, n, h, earlier[18], *counts(keys, matches, h)]
                assert data == list(next(saved)), data
        print(
            "Whole-link congruences agree for all 21 cases of history",
            history,
            flush=True,
        )
    assert next(saved, None) is None and next(base, None) is None


def recovery():
    # For each potential set of active slots, all missing pairs form a
    # matching. If some slot is inactive no active pair can be missing.
    def matchings(vertices):
        if not vertices:
            yield set()
            return
        x, *tail = vertices
        yield from matchings(tail)
        for j, y in enumerate(tail):
            for rest in matchings(tail[:j] + tail[j + 1 :]):
                yield rest | {(x, y)}

    checks = 0
    for n in (6, 7, 8):
        for missing in matchings(list(range(n))) if n == 8 else [set()]:
            complete = [
                t
                for t in combinations(range(n), 3)
                if not missing.intersection(combinations(t, 2))
            ]
            for mask in range(1 << n):
                size = [sum((mask >> v) & 1 for v in t) for t in complete]
                assert max(size) == 3 or min(size) <= 1
                checks += 1
    print("Verified the triangle choice in", checks, "graph and marking cases.")


def margins():
    assert 1 / logs(3)[1] > PL and 1 / logs(3)[0] < PU
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    mu = 10**6
    assert (1 - DU) * mu > 50044
    assert 50044 - (8 + 10) > 552
    # A stronger entropy comparison used in the model.
    assert 1 - DU > F(".000561")
    r = F(724)
    b = F("125.15")
    gap = r - 5 * b - F(2 * 149705, 20000)
    small = F("27.75")
    high = F("21.25")
    special = F("20.25")
    tail = F(".05")
    V = F("83.27")
    assert gap == F("83.2795") > V > max(3 * small, 2 * (high + special))
    assert high - tail - 21 == special - tail - 20 == F(".2")
    assert V - 2 * high == F("40.77") > 21 + F(".2")
    assert 6 * b - r == F("26.9") and F(1276) - 6 * b == F("525.1")
    assert 14 * F(".75") + 10 + 2 * F(".18") < high - tail
    assert 13 * F(".75") + 10 + 2 * F(".18") < special - tail
    # Exact integer levels after splitting the remainder families.
    for cutoff, loss in [(F(9), F("1.02")), (F(10), F(".12"))]:
        for nh, threshold in [(3, high), (2, special)]:
            assert (8 + nh) + cutoff + loss + F(".07") < threshold - tail
            assert (11 + nh) * F(".65") + 10 + loss + 2 * F(".06") < threshold - tail
    assert V - 2 * high - F("2.02") > 21 + F(".07")
    assert 13 * b + 21 < (1 - DU) * mu
    assert 8 * (1 - DL) * mu < DL * mu - b - 110000
    print(
        "Face margin, three short indices and two long indices",
        float(gap),
        float(3 * small),
        float(2 * (high + special)),
    )


def short_lists():
    """Compare the compressed lists with exact cyclic sums on small groups."""
    from itertools import accumulate

    from check_height import direct_kernel
    from height_kernels import GRID, lists

    changes = 0
    for width in (1, 2, 4):
        for t in (F(".59805"), F(".63")):
            args = (t, 5, 11, 2, width, 5)
            raw = lists(*args)
            coded = lists(*args, credit=True)
            for ((r, d), table), (key, old) in zip(coded, raw, strict=True):
                assert (r, d) == key and not d
                n = 2 ** (r - 1)
                exact = direct_kernel(r, t, 0)
                for h in range(4):
                    for i in (0, 1):
                        upper = [
                            F(row[4 + i], GRID)
                            for row in table
                            if row[2] == h
                            for _ in range(row[3])
                        ]
                        assert upper == sorted(upper, reverse=True)
                        target = sorted(
                            [
                                abs(exact[j] + (-1) ** i * exact[n + j]) / 2
                                for j in range(h, n, 4)
                            ],
                            reverse=True,
                        )
                        assert all(
                            a <= b
                            for a, b in zip(
                                accumulate(target), accumulate(upper), strict=True
                            )
                        )
                changes += int(old != table)
    assert changes > 0
    print(
        "Checked every prefix sum in 24 small compressed outputs.",
        changes,
        "differ from the previous rounding.",
    )


def price():
    q = 18
    t = F(".59805")
    seed = list(read("rectangle_seed"))
    assert [j for j, v in seed] == list(range(19)) and all(v > 0 for j, v in seed)
    den = 2**19 * (2**20 * 2**34) ** 18
    b = F(sum(v for _, v in seed), den)
    assert b < F(".184451831")
    for n, scale in [(19, 2**17), (20, 2**19)]:
        f = [ceil(scale * (2 * t) ** j * (2 - 2 * t) ** (n - j)) for j in range(n + 1)]
        assert max(f) < 998244353
        assert sum(comb(n, i) * v * v for i, v in enumerate(f)) < 998244353 * 3221225473
    assert PU * logs(PU / (1 - PU))[1] < F(".4881")
    ratio = (2 * (t * t + (1 - t) ** 2)) ** q / 2
    prev = 19
    start, stop = 26, 257
    source = list(read("form_rank"))
    assert [tuple(row[:-1]) for row in source] == [
        (18, 59805, 20, stop, 7, 32, start, r, i)
        for r in range(start, stop + 1, 7)
        for i in range(8)
    ]
    for j in range(0, len(source), 8):
        part = source[j : j + 8]
        v = part[0][-3]
        assert v - prev == 7
        prev = v
        u = [F(row[-1], 2 ** (v + 42 * q)) for row in part]
        val = sum(u[:7]) + min(u[7], ratio**7 * b)
        b = F(ceil(2**96 * val), 2**96)
        if v in (124, 236):
            print("Order-18 bound at", v, float(b))
            assert b < (F(".045528969") if v == 124 else F(".013163680"))
    print("Order-18 bound at", stop, float(b))
    assert b < F(".011212396")
    eta = F("1.00401738199")
    rate = F(".0057842461")
    assert b < (eta - 1) * eta**256 and logs(eta)[1] < rate

    def cost(t):
        return max(kl(p, t) for p in (PL, PU))

    a, c = F(".632267"), F(".615719")
    beta, binary = F(".000891061"), F(".000002772")
    al, au = logs(3)
    d = entropy(PL, 0)
    slope = d + cost(c) - 1 + binary / 4
    gap = logs(a / (1 - a))[0] - logs(c / (1 - c))[1]
    assert slope < 0 and gap > 0
    u = d + cost(a) + beta / 4 + al * SIG / 3 * slope - gap * (SIG - PU)
    e = rate + 36 * cost(t)
    assert e < F(".123720279")
    assert (F(17, 2) - e) * al > 12
    v = (
        1
        + 18 * (2 * d - 1)
        + e
        + (F(17, 2) * (1 + F(".000459283")) - e + 36 * cost(F(".6309297")))
        * (au * SIG - 1)
    )
    row = au * SIG / 3 + 96 * u - (beta + 4 * kl(SIG, a, 0)) / 3
    grouping = (14 * row + 64 * v) / 78
    print("Ranks, grouping, price", float(v), float(grouping), float(3 * grouping / 2))
    assert (
        v < F("17.389464")
        and row < F("89.912373")
        and grouping < F("30.406397")
        and 3 * grouping / 2 < F("45.609595")
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--kernels", action="store_true")
    args = parser.parse_args()
    margins()
    recovery()
    price()
    if args.kernels:
        short_lists()
    lift_span()
    cases()
