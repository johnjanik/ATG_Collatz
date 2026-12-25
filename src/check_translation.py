"""Certificates and independent small cases for Translation entropy."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import ceil, comb, isqrt, log, log2, perm

from carry_pressure import array_bound
from check_increments import read
from check_reading import smooth_part
from check_shared import DL, DU, PL, PU, entropy, kl, logs
from compatible_middle import constant
from scattered_bins import groups
from shared_digits import parity
from translation_stats import CASES, code, region, rows


def constants():
    # Mask tail and entropy gain, with all logarithms rounded outwards.
    scarcity = F(".53") * kl(F(".516"), PL, 0) - entropy(F(".002"), 0)
    assert scarcity > F(".00017") > F(".000002")
    assert 8 * F(".00012515") - F(".001") < F(".000002")
    # ln(2) < 25/36 from 1+x+x^2/2!+...+x^4/4! > 2 at x=25/36.
    x = F(25, 36)
    assert 1 + x + x**2 / 2 + x**3 / 6 + x**4 / 24 > 2
    L = F(".000237")
    assert F(".72") * L > F(".00017") and 4 * L < F(".001")
    assert entropy(L, 0) < F(".004") and F(".54") - F(".004") > F(".53")
    assert 2 * L < F(".53") * F(".032") ** 2
    # Deterministic positions at the ends of short quartets.
    L = F(".0013")
    assert F(".72") * L > F(".00093")
    assert F(".002") + 15 * 4 * L + entropy(L, 0) < F(".095")
    for size, gain, base, rate, popular, small in [
        (".5505", ".00017", ".54", ".000016", ".000014", ".000012"),
        (".1000", ".00093", ".095", ".000090", ".000080", ".000070"),
    ]:
        n, g, h, k, a, b = map(F, (size, gain, base, rate, popular, small))
        assert n - k > h and 10 * k < g
        assert k - a >= F(".000002") and (k - b) / 2 >= F(".000002")
    assert F(".45") + F(".1") < F(".5505")
    assert F(".27") + F(".28") < F(".5505")
    # Uniform bound on group branching, including the final incomplete group.
    for b in range(1, 13):
        for j in range(min(4, b)):
            assert comb(b - 1, j) ** 3 <= 2 ** (2 * b)
    assert F(12, 9) ** 3 < 4

    # The complete 9 by 14 array at four bits, including upward rounding.
    e, r, tau, gain = F(".00052"), F(".000671"), F(".553"), F(".23530")
    [(a, b)] = [
        (a, b)
        for l, t, n, a, b in read("height_pressure")
        if (l, t, n) == (14, 5530000, 4)
    ]
    assert F(a, b) == array_bound(4, tau, 14)
    odds = tau / (1 - tau)
    assert 9 * PU * logs(odds)[1] < F("1.744")
    assert (
        9 * (1 + logs(1 - tau)[0] + PL * logs(odds)[0]) - logs(F(a, b))[1] / 56 > gain
    )
    assert F(".71") / 14 - (1 - DU) < r and e < r
    cost = (1 - gain) * F(".71") + (F("1.744") + gain) * e + 8 * r
    threshold = 9 * DL - 8 + F(".001")
    assert cost < F(".54934")
    assert threshold > F(".550599") > cost + F(".0012")
    assert threshold - F(".45") > F(".100599")
    assert DU - F(".435") < F(".515")
    assert PU * logs(PU / (1 - PU))[1] < F(".50")
    assert 1 - F(".515") / F(".99") > F(".47")
    assert F(".515") + F(".035") < F(".5505")
    assert 1 - (1 - F(".515")) * F(".96") + F(".010") < F(".5505") - F(".006")
    assert F(".515") * F(".19") + (F(".435") + F(".50") + 1) * e < F(".099")
    print("Mask, 9 by 14 array and spacing certificates passed. Cost", float(cost))


def moving_cuts():
    # Test different internal weights and suffix moduli. Equal lift forces
    # one difference of suffix links, then different odd dilations per row.
    m, k, h = 20, 13, 7
    *_, G, _, families = groups(m, k, h)
    pick = {}
    for w, y in families[1, 0].items():
        pick.setdefault(y // G, []).append(w)
    family = max(pick.values(), key=len)
    words = sorted(family)[:9]
    assert len(words) == 9
    links = [constant(w) for w in words]
    lifts = [v - links[0] for v in links]
    distinct = False
    for u in range(m):
        heads = [w % (1 << u) for w in words]
        tails = [w >> u for w in words]
        suffix = [constant(w) for w in tails]
        moduli = [3 ** w.bit_count() for w in tails]
        distinct |= len(set(moduli)) > 1
        for j in range(9):
            delta = suffix[j] - suffix[0]
            assert (1 << u) * delta == lifts[j] - moduli[j] * constant(
                heads[j]
            ) + moduli[0] * constant(heads[0])
            assert (lifts[j] - (1 << u) * delta) % min(moduli) == 0
            for B in range(1, m - u + 1):
                x = -(suffix[0] + delta) * pow(moduli[j], -1, 1 << B) % (1 << B)
                assert parity(x, B) == tails[j] % (1 << B)
    assert distinct
    print("Unequal row weights and all intervals in the nine-word test passed.")


def root_upper(x):
    """An upper bound on x^(1/32) using five ceiling square roots."""
    scale = 1 << 192
    y = ceil(x * scale)
    for _ in range(5):
        y = 1 + isqrt(y * scale - 1)
    return F(y, scale)


def renewal():
    # At b>=129 all four upper summands have successive ratio below 1/2.
    # Bound the tail of the third sum before subtracting the unweighted term.
    ratio = F(129, 126) * (1 - PL)
    assert ratio**31 < F(1, 2) ** 32
    assert ratio**32 * 2 < F(1, 2) ** 32
    assert ratio**32 * F(129, 128) < F(1, 2) ** 32

    def pi(r, b):
        return comb(b - 1, r - 1) * PU**r * (1 - PL) ** (b - r)

    a = b = c = d = F(0)
    for i in range(2, 130):
        mult = 2 if i == 129 else 1
        a += mult * pi(2, i) * root_upper(F(i - 1))
        if i >= 4:
            b += mult * pi(4, i) * root_upper(1 / pi(4, i))
            d += mult * pi(4, i) * root_upper(pi(4, i))
        if i > 16:
            c += mult * pi(4, i) * (root_upper(F(2) ** i) - int(i < 129))
    for value, major, r, bound, rate in [
        (a, "1.019301", 2, ".28", ".000049"),
        (b, "1.062727", 4, ".45", ".000218"),
        (1 + c, "1.000178", 4, ".002", ".000021"),
    ]:
        assert value < F(major)
        assert F(bound) / 32 - PU / r * logs(F(major))[1] > F(rate)
    assert d < F(".941454") and ratio**33 < F(1, 2) ** 32
    assert -F(".435") / 32 - PL * logs(F(".941454"))[1] / 4 > F(".000134")
    assert F(".000134") * F(".09") > F(".000002")
    print("Renewal expectations below", *(float(x) for x in (a, b, 1 + c, d)))


def H(counter):
    n = counter.total()
    return sum(v / n * log2(n / v) for v in counter.values() if v)


def finite_entropy(values, m):
    """Numerical regression only. The asymptotic constants use rationals."""
    n = len(values)
    diff = Counter((x - y) % (1 << m) for x in values for y in values)
    bits = []
    for i in range(m):
        counts = Counter(x % (1 << i) for x in values)
        ones = Counter(x % (1 << i) for x in values if x >> i & 1)
        bits.append(sum(F((c - 2 * ones[x]) ** 2, c * n) for x, c in counts.items()))
    cost = sum(x * (1 - x) for x in bits) + sum(
        max(0, y - (1 + x) / 2) ** 2 for x, y in pairwise(bits)
    )
    assert H(diff) - log2(n) + 1e-12 >= float(cost) / (2 * log(2))
    # Full L^9 bound for this empirical measure before any asymptotic saving.
    assert sum(x**9 for x in diff.values()) <= n**7 * sum(x * x for x in diff.values())


def small():
    for n in range(1, 9):
        for subset in combinations(range(8), n):
            finite_entropy(subset, 3)
    for b in (0, 1):
        # At a fixed incoming borrow the equal-bit cases propagate b.
        # Unequal cases propagate opposite borrows.
        outgoing = {(x, y): int(x - y - b < 0) for x, y in product(range(2), repeat=2)}
        assert outgoing[0, 0] == outgoing[1, 1] == b
        assert outgoing[1, 0] == 0 and outgoing[0, 1] == 1

    # High affinity sums over all shifts equal the ratio of moments.
    for weights in product(range(4), repeat=4):
        if not any(weights):
            continue
        c = Counter(dict(enumerate(weights)))
        scores = [sum(c[i] ** 8 * c[(i - t) % 4] for i in c) for t in c]
        assert sum(scores) == c.total() * sum(x**8 for x in weights)
        assert sum(scores) <= sum(x > 0 for x in weights) * scores[0]

    # Exhaustively check prefix triangularity, gap nesting, and pair factors.
    for m in range(1, 10):
        seen, nesting = {}, {}
        for w in range(1 << m):
            c = constant(w)
            k = w.bit_count()
            a = [-1] + [i for i in range(m) if w >> i & 1]
            for i in range(m):
                key = (k, i, c % (1 << i))
                assert seen.setdefault(key, w % (1 << i)) == w % (1 << i)
                assert ((c ^ w) >> i) & 1 == (
                    sum(
                        (1 << j) * 3 ** (k - (w % (1 << (j + 1))).bit_count())
                        for j in a[1:]
                        if j < i
                    )
                    >> i
                ) & 1
            two, four = code(w, m, 2), code(w, m, 4)
            assert nesting.setdefault((k, two), four) == four
            total = 0
            for j in range(2, k + 1, 2):
                prev = a[j - 2]
                total += (
                    3 ** (k - j)
                    * F(2) ** prev
                    * (3 * 2 ** (a[j - 1] - prev) + 2 ** two[j // 2 - 1])
                )
            if k % 2:
                total += 1 << a[-1]
            assert total == c
    print(
        "All 255 nonempty subsets modulo eight and all words through length nine passed."
    )


def finite_table():
    table = list(read("translation_stats"))
    assert len(table) == 3 * len(CASES)
    for args in CASES:
        sub = [x for x in table if x[:3] == args]
        assert len(sub) == 3 and [x[5] for x in sub] == [0, 1, 2]
        for *_, count, peak, pairs, eq2, eq4, dif2, dif4 in sub:
            assert 0 <= eq2 <= eq4 <= pairs and 0 <= dif4 <= dif2 <= pairs
            assert eq2 + dif2 <= pairs and eq4 + dif4 <= pairs
            assert count * perm(9, 9) <= pairs <= count * perm(peak, 9)
            assert pairs % (2 * perm(9, 9)) == 0 and count % 2 == 0
    assert list(rows(*CASES[0])) == table[:3]
    assert [x[6:9] for x in table[::3]] == [
        (0, 0, 0),
        (2494, 20, 268295328000),
        (182, 12, 492791040),
        (0, 0, 0),
    ]
    assert [x[6] for x in table] == [
        0,
        0,
        736,
        2494,
        16886,
        91280,
        182,
        1930,
        59148,
        0,
        0,
        160,
    ]
    assert (table[3][10], table[3][-1]) == (14515200, 258120898560)
    # Recover the small-valuation witness separately by testing the proposed t.
    m, k, h = CASES[1]
    *_, g, _, families = groups(m, k, h)
    t = 342692
    assert smooth_part(t) == 4 and region(t, m) == 0
    words = families[1, 0]
    x = {constant(w): w for w, y in words.items() if y // g == 3}
    y = {constant(w): w for w, z in words.items() if z // g == 51}
    common = [c for c in x if c + t in y]
    assert len(common) == 11 and min(common) == 2453147
    assert all(code(x[c], m, 4) != code(y[c + t], m, 4) for c in common)
    assert code(x[min(common)], m, 4) == (5, 5, 5, 3, 2)
    assert code(y[min(common) + t], m, 4) == (5, 5, 4, 5, 1)
    finite_entropy(common, m)
    print("Table and 11-link translation between bins 3 and 51 passed.")


if __name__ == "__main__":
    constants()
    moving_cuts()
    renewal()
    small()
    finite_table()
