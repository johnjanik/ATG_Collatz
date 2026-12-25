"""Directed constants, exact table matches and small independent enumerations."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import pairwise
from math import comb

from anchor_filters import (
    CUT,
    RATIO_HEADER,
    base_numerators,
    common_labels,
    terminal_depth,
    terminal_tag,
)
from anchor_moment import OPTION
from anchor_quotients import CASES, row, solve
from check_compatible import rates
from check_increments import read
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from compatible_middle import constant
from recurring_scores import examples
from shared_digits import parity


def chart():
    labels = common_labels()
    assert labels == [
        227,
        1201,
        1331,
        2338,
        2663,
        3539,
        4286,
        4351,
        5033,
        5098,
        5747,
        6007,
    ]
    assert all(all(z % (1 << CUT) == 0 for z in zs) for _, zs, _ in examples())
    data = list(read("anchor_ratios"))
    old = {r[0]: r for r in read("recurring_scores")}
    terms = defaultdict(list)
    for r in read("anchor_prefixes"):
        terms[r[0]].append(r)
    assert len(data) == len(terms) == len(old) == 220
    assert {r[1] for r in data} == set(old) == set(terms)
    vals = base_numerators(6315)
    ix = RATIO_HEADER.index("ratio_6315_e6")
    for rank, r in enumerate(data, 1):
        mask = r[1]
        assert (
            rank == r[0]
            and tuple(i for i in range(12) if (mask >> i) & 1 == 0) == r[2:5]
        )
        assert old[mask][2:5] == r[5:8] and old[mask][-1] == r[ix]
        assert r[RATIO_HEADER.index("ratio_5000_e6")] == (1 << 22) * 10**6 // 3
        table = terms[mask]
        assert [(a[1], a[2]) for a in table] == [
            (j, comb(6, j) << 16) for j in range(7)
        ]
        assert [a[3] for a in table] == [0, 0, 0, 0, 3, 4, 1]
        numerator = sum(a[-1] for a in table)
        assert r[8] == table[-1][-1] * 10**6 // numerator
        assert r[9] == sum(a[4] for a in table) * vals[126] * 10**6 // numerator
        assert r[10] == r[5] * vals[126] * 10**9 // numerator
        assert r[ix] == numerator * 10**6 // (3 * vals[126])
        assert tuple(sum(a[i] for a in table) for i in range(5, 8)) == r[5:8]
    assert sum(a[4] for t in terms.values() for a in t) == 2939819
    assert [sum(t[j][5] for t in terms.values()) for j in range(7)] == [
        0,
        0,
        0,
        0,
        0,
        1320,
        59,
    ]
    assert [sum(t[j][7] for t in terms.values()) for j in range(7)] == [
        0,
        0,
        0,
        0,
        0,
        880,
        55,
    ]
    assert all(r[5:8] == (6, 4, 4) for r in data[-8:])
    assert [r[8] for r in data[-3:]] == [901208, 836522, 825565]
    assert all(r[2:4] == (3, 4) for r in data[-3:])
    gaps = sorted(((b[ix] - a[ix], b[0]) for a, b in pairwise(data)), reverse=True)
    assert gaps[:2] == [(412538203163, 217), (406390091776, 218)]
    for t, rank in [
        (5500, 220),
        (6000, 220),
        (6200, 220),
        (6315, 220),
        (6500, 218),
        (7000, 218),
    ]:
        assert (
            max(data, key=lambda r: r[RATIO_HEADER.index(f"ratio_{t}_e6")])[0] == rank
        )
    print(
        "All 220 unrestricted scores, 1540 prefix terms and two largest gaps verified."
    )


def envelope():
    # P_i(x) counts anchors by total weight, x=t/(1-t).
    # A common factor x**(-126)/3 has no effect on the maximum.
    n = 154
    rows = list(read("anchor_totals"))
    scores = list(read("anchor_ratios"))
    polys = {}
    w = base_numerators(6315)
    for (rank, mask, *c), r in zip(rows, scores, strict=True):
        assert (rank, mask) == r[:2] and len(c) == 199 and min(c) >= 0
        assert sum(c) == 1 << 22 and sum(c[n + 1 :]) == 0
        assert (
            sum(a * b for a, b in zip(c, w, strict=True)) * 10**6 // (3 * w[126])
            == r[RATIO_HEADER.index("ratio_6315_e6")]
        )
        polys[rank] = c[: n + 1]
    assert sum(c[154] for c in polys.values()) == polys[218][154] == 1
    assert polys[220][152] > 0 and sum(polys[220][153:]) == 0
    offsets = {mask: zs for mask, zs, _ in examples()}[scores[217][1]]
    counts = [parity((3385855 + z) % (1 << 22), 22).bit_count() for z in (0, *offsets)]
    assert counts == [19, 18, 17, 17, 16, 16, 19, 17, 15]

    def ratio(c):
        return F(sum(a * b for a, b in zip(c, w)), 3 * w[126])

    full = [ratio(c) for c in polys.values()]
    low = [ratio(c[:149]) for c in polys.values()]
    assert all(a < b for a, b in pairwise(full))
    assert [round((low[i] - low[i - 1]) / 100) for i in (216, 217)] == [5381, 1308]
    tail = [a - b for a, b in zip(full, low, strict=True)]
    assert [round((tail[i] - tail[i - 1]) / 100) for i in (216, 217)] == [-1255, 2755]
    dec = F(1263, 737) ** 28 / 3
    assert 1183267 < dec < 1183268 and full[213] < full[217] - dec < full[214]
    assert full[218] - full[216] > 450000
    for r, value, cut in zip(scores, full, low, strict=True):
        assert r[RATIO_HEADER.index("through_148_e6")] == int(10**6 * cut)
        assert F("2.854e-7") < r[5] / (3 * value) < F("1.035e-6")
        assert F("1.902e-7") < r[7] / (3 * value) < F("7.387e-7")

    def difference(i, j):
        return [a - b for a, b in zip(polys[i], polys[j], strict=True)]

    # Return P(p+y) by an in-place triangular Taylor shift.
    def shift(values, p=1):
        c = list(values)
        for j in range(n):
            for k in range(n - 1, j - 1, -1):
                c[k] += p * c[k + 1]
        return c

    for i in range(1, 221):
        if i not in {214, 218, 220}:
            # On 1<x<=7/4 substitute x=1+3y/(4+4y).
            a = shift(difference(220, i))
            b = [v * 3**k * 4 ** (n - k) for k, v in enumerate(a)]
            c = shift(b[::-1])[::-1]
            assert min(c) >= 0 and c[-1] > 0
        if i != 218:
            # On x>=7/4 use x=(7+y)/4.
            a = difference(218, i)
            b = shift([v * 4 ** (n - j) for j, v in enumerate(a)], 7)
            assert b[0] > 0 and min(b) >= 0

    def at(c, t):
        return sum(v * t**i * (10**12 - t) ** (n - i) for i, v in enumerate(c) if v)

    for i, j, lo in [(214, 220, 501608788715), (220, 218, 634651994074)]:
        c = difference(i, j)
        signs = [a > 0 for a in shift(c) if a]
        assert sum(a != b for a, b in pairwise(signs)) == 1
        assert at(c, lo) > 0 > at(c, lo + 1)
        print("Unique change of maximizer", i, j, lo, "to", lo + 1, "in trillionths")


def direct_pair():
    # Exhaust the first input on two six-bit blocks. Verify the exact
    # terminal classes as well as the two laws on successful paths.
    def word(x, b):
        w = parity(x, b)
        return w, w.bit_count(), constant(w)

    low = [word(x, 6) for x in range(64)]
    f = [1577**i * 923 ** (6 - i) for i in range(7)]

    def ok(w, t, h):
        return all(
            3 ** (h + (w % (1 << j)).bit_count()) >= 1 << (j + t) for j in range(1, 7)
        )

    def choices(z, v, t, h):
        valid = []
        norm = 0
        for a, (w, k, c) in enumerate(low):
            other, l, link = low[(a + z) % 64]
            norm += f[k] * f[l]
            if k == l == v and ok(w, t, h) and ok(other, t, h):
                valid.append(link - c)
        return valid, norm

    results, sizes = solve(((6, 5), (12, 8)), (1528,))
    assert sizes == [2, 2]
    raw = Counter()
    adjusted = Counter()
    counts = Counter()
    changes, den = choices(8, 5, 0, 0)
    for change in changes:
        state = (1528 - 3**3 * change) // 64
        zs = pow(-27, -1, 64) * state % 64
        rest, den2 = choices(zs, 3, 6, 5)
        for delta in rest:
            q = ((state - delta) // 64,)
            raw[q] += F((f[5] * f[3]) ** 2, den * den2)
            adjusted[q] += F(1, len(changes) * len(rest))
            counts[q] += 1
    assert {q: (v, raw[q], adjusted[q]) for q, v in counts.items()} == results
    assert sum(counts.values()) == 7 and counts[(0,)] == 5 and adjusted[(0,)] == F(3, 4)
    # A second lift has two distinct vectors of local losses. Compute
    # actual labels from complete words, independently of the bin test.
    cuts = ((6, 5), (12, 8))
    lift, delta = -136, 181
    table = {}
    for x in range(4096):
        w = parity(x, 12)
        if (w & 63).bit_count() != 5 or w.bit_count() != 8:
            continue
        if not (ok(w & 63, 0, 0) and ok(w >> 6, 6, 5)):
            continue
        c = constant(w)
        y = c * pow(1 << 15, -1, 3**8) % 3**8
        table[x] = (w, c, y)
    g = 3**6  # 729 <= 2*floor(6561/8)+1 < 2187
    shift = lift * pow(-(3**8), -1, 4096) % 4096
    expected = {}
    for x, (w, c, y) in table.items():
        other = table.get((x + shift) % 4096)
        if other is None:
            continue
        u, d, t = other
        if d - c != lift or y // g != t // g or t - y != delta:
            continue
        cell = []
        raw, bridge = F(1), F(1)
        for j, weight, previous in [(0, 5, 0), (6, 3, 5)]:
            a, b = (w >> j) & 63, (u >> j) & 63
            z = (constant(a) - constant(b)) * pow(3**weight, -1, 64) % 64
            count, norm = choices(z, weight, j, previous)
            prob = F(f[weight] ** 2, norm)
            chi = len(count) * prob
            level = next(i for i in range(64) if chi * 2**i > F(1, 2))
            assert chi * 2**level <= 1
            cell.append(level)
            raw *= prob
            bridge /= len(count)
        key = ((0,), tuple(cell))
        n, r, b = expected.get(key, (0, F(), F()))
        expected[key] = n + 1, r + raw, b + bridge
    for sign in (-1, 1):
        actual, _ = solve(cuts, (sign * lift,), select=(3, (sign * delta,)), split=True)
        assert actual == expected
    assert {key[1]: (x[0], x[2]) for key, x in expected.items()} == {
        (2, 4): (2, F(1, 3)),
        (2, 5): (2, F(1, 3)),
    }
    for (_, cell), (_, raw, bridge) in expected.items():
        assert bridge < raw * 2 ** (sum(cell) + 2) <= 4 * bridge
    for n in range(1, 11):
        for w in range(1 << n):
            k = w.bit_count()
            r = terminal_depth(n, k)
            assert terminal_tag(w, n, r) == constant(w) % 3**r
    tests = list(read("anchor_quotients"))
    assert tests == [row(c) for c in CASES]
    assert [r[6:10] for r in tests] == [
        (5, 3, 3, 3),
        (6, 5, 3, 3),
        (3, 2, 2, 2),
        (3, 2, 2, 2),
        (8, 4, 3, 3),
    ]
    print(
        "Branches, signed bins, loss levels, terminal tags and five nine-input histograms verified."
    )


def inequalities():
    rows = list(read("anchor_moment"))
    assert OPTION == (7, 63080, 20, 87, 6, 64, 21)
    b, eta, lograte = rates(OPTION, rows)[87]
    P = F(".00021183")
    assert b < F(".00014870") and eta == F("1.000146834") and lograte < P
    # The displayed bound on b is rounded upwards. Compare the actual
    # numerator with the renewal condition before rounding.
    assert b < (eta - 1) * eta**86
    xi2 = F(".00000011")
    xi9 = F(".00000908")
    assert 2 * kl(PU, F(".6308")) < xi2 and 9 * kl(PL, F(".6315")) < xi9
    cap = F(".00012515")
    target = F(".001")
    u = target - 7 * cap - xi2
    assert u == F(".00012384") and 7 * u - P == F(".00065505")
    assert 8 * (7 * u - P) - 13 * F(".000403") == F(".0000014")
    drop = F(".0001")
    assert F(".000403") - 8 * drop / 13 > F(".000341")
    assert (8 * (7 * u - P - drop)) / 13 > F(".00034156")
    assert target - cap + F(".000341") > F(".001215")
    bound = (13 * (F(".001332") + xi9) + 56 * (7 * cap + xi2) + 8 * (P + drop)) / 69
    assert bound < F(".000999908") < target
    assert (
        8 * PL**2 * F(".00052") ** 2 * logs(F(271828, 100000))[0]
        > F(".000001242")
        > 8 * cap - target
    )
    assert DU < F(".95") and DL > F(".9499")
    assert F(".05052") + 8 * F(".00052") + F(".95") - DL < F(".054725")
    print("Seventh moment", float(b), float(lograte), "upper count", float(bound))


def price():
    # Link-windows Theorem 14 with the entropy of the fixed-weight union.
    def odds(t, i=1):
        return logs(t / (1 - t))[i]

    def loss(t):
        return max(kl(PL, t), kl(PU, t))

    a, y, t = F(".63225"), F(".6157"), F(".6308")
    n = (
        DU
        + loss(a)
        + (DU + loss(y) - 1) / 3
        + (3 * F(".00091093") + F(".00000513")) / 12
    )
    n -= (odds(a, 0) - odds(y)) * (SIG - PU)
    K = entropy(SIG, 0) + entropy(4 * PL - 3 * SIG, 0) / 3
    assert 4 * PL - 3 * SIG > F(1, 2)
    e = F(".00452965") + 36 * loss(F(".5975"))
    slope = 17 * (1 + F(".00047167")) / 2 - e + 36 * loss(t)
    assert 64 * slope * logs(3)[0] > 14 * (95 * (odds(a) - odds(y, 0)) + odds(SIG))
    v = 1 + 18 * (2 * DU - 1) + e + slope * (logs(3)[1] * SIG - 1)
    group = (14 * (95 * n + K) + 64 * v) / 78
    assert K < F("1.266290") and n < F(".93322852") and v < F("17.392128")
    assert group < F("30.410490") and 3 * group / 2 < F("45.61574")
    print(
        "Row sum, grouping, uniform price", float(K), float(group), float(3 * group / 2)
    )


if __name__ == "__main__":
    chart()
    envelope()
    direct_pair()
    inequalities()
    price()
