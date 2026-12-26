"""Verify the arithmetic transfer, the two pressure rates and the price bound."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, perm, prod

from carry_pressure import SCALE, primitive, weights
from check_carries import fourth_root_upper
from check_compatible import rates
from check_increments import read
from check_shared import DU, PL, PU, SIG, entropy, kl, logs
from completion_rank import OPTION
from pair_transfer import CAPS, CASES
from scattered_bins import paths
from transfer_moments import PARAMETERS


def local_link(w):
    value, pos = 0, 0
    while w:
        if w & 1:
            value = 3 * value + (1 << pos)
        w >>= 1
        pos += 1
    return value


def source(b, weights_, mins, h):
    """Filter the whole surviving words, independently of the local lists."""
    m, k = len(weights_) * b, sum(weights_)
    d = 3**k
    g = 1
    ceiling = 2 * ((d + k * d // (3 * 2**m)) // 2**h) + 1
    while 3 * g <= ceiling:
        g *= 3
    inv = pow(2 ** (m + h), -1, d)
    groups = defaultdict(list)
    for w, c in paths(m, k):
        blocks = tuple(w >> (i * b) & ((1 << b) - 1) for i in range(len(weights_)))
        if tuple(map(int.bit_count, blocks)) != weights_:
            continue

        def min_time(x):
            sizes = [
                (3 ** (x % (1 << j)).bit_count()) * 2 ** (b - j) for j in range(b + 1)
            ]
            return sizes.index(min(sizes))

        if tuple(map(min_time, blocks)) != mins:
            continue
        assert local_link(w) == c
        groups[(inv * c % d) // g].append(tuple(map(local_link, blocks)))
    return list(groups.values())


def prepare(groups):
    """Use dictionary membership for unrestricted pair counts at each piece."""
    alphabet = list(map(set, zip(*(x for g in groups for x in g))))
    gaps = {}
    den = []
    nine_rows = []
    masses = Counter()
    parent, degree, refined = [], [], []
    for group in groups:
        if len(group) < 9:
            continue
        pair = [[None] * len(group) for _ in group]
        individual = [[None] * len(group) for _ in group]
        for i, j in combinations(range(len(group)), 2):
            u, v = sorted((group[i], group[j]))
            gap = tuple(a - b for a, b in zip(u, v))
            if gap not in gaps:
                gaps[gap] = len(den)
                den.append(
                    prod(sum(x + d in s for x in s) for s, d in zip(alphabet, gap))
                )
            l = gaps[gap]
            masses[l] += perm(len(group) - 2, 7)
            pair[i][j] = pair[j][i] = l
            individual[i][j] = individual[j][i] = len(parent)
            parent.append(l)
            degree.append(perm(len(group) - 2, 7))
        for ix in combinations(range(len(group)), 9):
            matrix = tuple(tuple(pair[i][j] for j in ix) for i in ix)
            nine_rows.append((len(group), matrix))
            refined.append(tuple(tuple(individual[i][j] for j in ix) for i in ix))
    return (
        nine_rows,
        den,
        [F(masses[i], s) for i, s in enumerate(den)],
        (parent, degree, refined),
    )


def prim(matrix, price, rank):
    # Prim's algorithm, growing a connected subtree from vertex zero.
    pool = {j: matrix[0][j] for j in range(1, 9)}
    num = den = 1
    while pool:
        i = min(pool, key=lambda j: rank[pool[j]])
        x = price[pool.pop(i)]
        num *= x.numerator
        den *= x.denominator
        for j in pool:
            if rank[matrix[i][j]] < rank[pool[j]]:
                pool[j] = matrix[i][j]
    return F(num, den)


def rank_of(price):
    return {
        i: t for t, i in enumerate(sorted(range(len(price)), key=price.__getitem__))
    }


def refined_audit(details, den, records, cap):
    parent, degree, matrices = details
    remaining = degree.copy()
    limit = perm(cap - 2, 7) ** 8
    active = set(range(len(records)))
    start = rounds = 0
    while active:
        total = [0] * len(den)
        for h, n in zip(parent, remaining):
            total[h] += n
        assert sum(total) == len(active) * 36 * factorial(7)
        price = [min(n, F(total[h], den[h])) for h, n in zip(parent, remaining)]
        order = rank_of(price)
        deleted = {j for j in active if prim(matrices[j], price, order) <= limit}
        if not deleted:
            break
        if rounds == 0:
            start = len(deleted)
        rounds += 1
        for j in deleted:
            for k, row in enumerate(matrices[j]):
                for i in row[:k]:
                    remaining[i] -= factorial(7)
        assert min(remaining) >= 0
        active -= deleted
    above = sum(size > cap and i not in active for i, (size, _) in enumerate(records))
    return start, len(records) - len(active), above, rounds, len(active)


def audit():
    expected = list(read("pair_transfer"))
    n = 0
    for b, w, mn, depths in CASES:
        for h in depths:
            groups = source(b, w, mn, h)
            records, den, price, details = prepare(groups)
            rank = rank_of(price)
            upper = max(price)
            assert sum(price[i] * den[i] for i in range(len(price))) == len(
                records
            ) * 36 * factorial(7)
            first = []
            for size, mat in records:
                growth = prim(mat, price, rank)
                worst = max(rank[i] for row in mat for i in row if i is not None)
                star = min(prod(price[i] for i in row if i is not None) for row in mat)
                first.append((size, growth, worst, star))
            for cap in CAPS:
                cut = perm(cap - 2, 7) ** 8
                active = {i for i, (_, x, _, _) in enumerate(first) if x > cut}
                start = len(records) - len(active)
                rounds = int(start > 0)
                # Repeatedly subtract the charges for the previous batch.
                charges = [int(price[i] * den[i]) for i in range(len(den))]
                removed = set(range(len(records))) - active
                while active and removed:
                    for j in removed:
                        mat = records[j][1]
                        for i in range(9):
                            for l in mat[i][:i]:
                                charges[l] -= factorial(7)
                    assert min(charges) >= 0 and sum(charges) == len(
                        active
                    ) * 36 * factorial(7)
                    current = [F(z, x) for z, x in zip(charges, den)]
                    order = rank_of(current)
                    removed = {
                        i for i in active if prim(records[i][1], current, order) <= cut
                    }
                    rounds += bool(removed)
                    active -= removed
                largest = max(
                    (rank[i] for i, x in enumerate(price) if x <= perm(cap - 2, 7)),
                    default=-1,
                )
                actual = (
                    len(w) * b,
                    b,
                    h,
                    cap,
                    sum(map(len, groups)),
                    len(groups),
                    max(map(len, groups)),
                    len(records),
                    sum(comb(min(len(g), cap), 9) for g in groups),
                    sum(size <= cap for size, _, _, _ in first),
                    start,
                    sum(size > cap and x <= cut for size, x, _, _ in first),
                    sum(a <= largest for _, _, a, _ in first),
                    sum(a <= cut for _, _, _, a in first),
                    len(records) - len(active),
                    sum(
                        size > cap and j not in active
                        for j, (size, _) in enumerate(records)
                    ),
                    rounds,
                    len(active),
                    upper.numerator,
                    upper.denominator,
                    *refined_audit(details, den, records, cap),
                )
                assert actual == expected[n], (actual, expected[n])
                n += 1
    assert n == len(expected) == 42
    print("Checked all 42 rows by whole words, Prim trees and incremental deletions.")


def transfer():
    assert PARAMETERS == (63020, 20, 111, 8, 64, 23)
    table = list(read("transfer_moments"))
    assert len(table) == 216
    t = F(".63020")
    k = max(kl(PL, t), kl(PU, t))
    assert k < F(".000001649")
    for q, p, r, bound in [
        (7, F(".00012713"), F("1.000088121"), F(".000088979")),
        (9, F(".00062210"), F("1.000431295"), F(".000452245")),
    ]:
        B, eta, rate = rates((q, *PARAMETERS), [row for row in table if row[0] == q])[
            111
        ]
        assert B < bound and B < (r - 1) * r**110 and eta == r and rate < p
    c7, c9 = F(".00015022"), F(".00065179")
    assert F(".00012713") + 14 * k < c7 and F(".00062210") + 18 * k < c9
    theta = 1 - DU
    gamma = theta / DU
    goal = F(".001")
    ref = F(".001276")
    lift = F(".000276")
    direct = theta / (1 + theta)
    edge = theta / (1 + 6 * theta)
    assert direct * (2 * ref - c9) > F(".00009056")
    assert goal * (1 + theta) - theta * c9 / 2 > F(".00103373")
    assert edge * (7 * ref - 8 * c7) > F(".0002975")
    assert (2 * goal - 8 * edge * c7) / (2 - 7 * edge) > F(".0011289")
    assert edge * (7 * F(".0011962") - 8 * c7) > lift
    assert edge * (7 * F(".0011962") - 8 * c7) > (
        F(".00027606") + 56 * gamma * (ref - goal)
    ) / (1 + 56 * gamma)
    for s, rate, increment in [
        (F(".00012515"), F(".00030235"), F(".00006108")),
        (F(".00012640"), F(".00027654"), F(".00005586")),
    ]:
        gain = 8 * gamma * (7 * (goal - 7 * s) - c7)
        assert gain > rate and gain / (2 + 56 * gamma) > increment
        if s == F(".00012640"):
            assert 7 * (goal - 7 * s) - c7 > F(".00065505")
            assert (gain + 56 * gamma * (ref - goal)) / (1 + 56 * gamma) > F(
                ".00027613"
            )
    print(
        "Verified the seventh and ninth moments, transfer thresholds and unrestricted rates."
    )


def price(recompute):
    for depth, t, value, bound in [
        (20, F(".632267"), F(1255727773625132498214350628979471, 2**127), F(".000011")),
        (
            23,
            F(".615719"),
            F(160060494376066596505400920240354299, 2**136),
            F(".000002772"),
        ),
        (
            23,
            F(".6309297"),
            F(309532693983986541194675551226539751, 2**136),
            F(".000005324"),
        ),
    ]:
        w = weights(depth, t)
        assert SCALE == 2**17 and max(w) < 998244353
        assert (
            sum(comb(depth, i) * v * v for i, v in enumerate(w))
            < 998244353 * 3221225473
        )
        if recompute:
            assert primitive(depth, t) == value
        assert (
            logs(
                1
                + (fourth_root_upper(value) + F(32 if depth == 20 else 54, SCALE)) ** 4
            )[1]
            < bound
        )
    # Use the archived integer bounds. check_links verifies the orbit input,
    # rounding allowance, and the binary fourth sums.
    value = list(read("link_ternary"))[-1][-1]
    assert value == 331809851345108431085018990726954
    upper = (fourth_root_upper(F(value, 2**118)) + 501 * F(2, 10**11)) ** 4
    eta = F("1.000977275668")
    c3 = F(".001409223")
    assert upper < (eta - 1) * eta**22 and logs(eta)[1] < c3
    assert rates(OPTION, list(read("completion_rank")))[236][2] < F(".00452965")
    a, b, c, t = F(".632267"), F(".615719"), F(".6309297"), F(1295, 2048)

    def odds(z, i=1):
        return logs(z / (1 - z))[i]

    def loss(z):
        return max(kl(PL, z), kl(PU, z))

    def beta(z):
        assert c3 + 4 * (odds(z) - odds(t, 0)) < 0
        assert PL * c3 - 4 * loss(z) > F(".000011")
        return PU * c3 + 4 * (loss(t) - min(kl(PL, z, 0), kl(PU, z, 0)))

    phi = (beta(c) + F(".000005324")) / 2
    assert phi < F(".000459283") and beta(a) < F(".000891061")
    d = entropy(PL, 0)
    address = (4 * (d + loss(c)) - 1 + (3 * beta(c) + F(".000005324")) / 4) / 3
    assert address < F(".93350281")
    n = d + loss(a) + (d + loss(b) - 1) / 3 + (3 * beta(a) + F(".000002772")) / 12
    n -= (odds(a, 0) - odds(b)) * (SIG - PU)
    k = entropy(SIG, 0) + entropy(4 * PL - 3 * SIG, 0) / 3
    assert 4 * PL - 3 * SIG > F(1, 2)
    e = F(".00452965") + 36 * loss(F(".5975"))
    slope = 17 * (1 + phi) / 2 - e + 36 * loss(c)
    assert 64 * (F(17, 2) - e) * logs(3)[0] > 14 * (
        95 * (odds(a) - odds(b, 0)) + odds(SIG)
    )
    v = 1 + 18 * (2 * d - 1) + e + slope * (logs(3)[1] * SIG - 1)
    g = (14 * (95 * n + k) + 64 * v) / 78
    assert n < F(".933222941") and k < F("1.266290") and v < F("17.39212644")
    assert g < F("30.4103932") and 3 * g / 2 < F("45.61559")

    assert F(".5975") < c < PL < a < t
    print("Upper price coefficient", float(3 * g / 2))


if __name__ == "__main__":
    transfer()
    price("--binary" in sys.argv)
    audit()
