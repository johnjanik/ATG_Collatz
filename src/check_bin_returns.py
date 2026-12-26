"""Verify the pair recurrence tables, the mask thresholds and the variable shift width."""

from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import comb, factorial, prod

from check_increments import read
from check_pair_transfer import local_link, source
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from pair_transfer import CAPS, CASES


def audit_band(alphabet, groups, caps):
    # Count both orientations directly and use membership tests on local links.
    edges = defaultdict(list)
    for z, g in enumerate(groups):
        for x, y in permutations(g, 2):
            edges[tuple(b - a for a, b in zip(x, y))].append((z, x, y))
    costs = {}
    repeated = represented = pairs = 0
    cross = F(0)
    k = len(alphabet)
    for delta, row in edges.items():
        factors = [
            sum(v + d in values for v in values) for d, values in zip(delta, alphabet)
        ]
        costs[delta] = [
            prod(v for j, v in enumerate(factors) if mask >> j & 1)
            for mask in range(1 << k)
        ]
        bins = Counter(z for z, _, _ in row)
        if len(bins) > 1:
            repeated += 1
            represented += len(row)
        pairs += len(row)
        cross += F(len(row) ** 2 - sum(n * n for n in bins.values()), prod(factors))
    info = pairs, len(edges), repeated, represented, cross.numerator, cross.denominator
    nines = sum(comb(len(g), 9) for g in groups)

    def scan(cap, masks):
        alive = set().union(*map(set, groups))
        first = rounds = 0
        n = nines
        while alive:
            degrees = defaultdict(list)
            for delta, original in edges.items():
                row = [x for z, x, y in original if x in alive and y in alive]
                for x in row:
                    weights = costs[delta]
                    if masks:
                        # Count alternate starts by exact support of the change,
                        # then sum over supports contained in the mask.
                        counts = [0] * (1 << k)
                        for u in row:
                            d = sum(1 << i for i in range(k) if x[i] != u[i])
                            counts[d] += 1
                        for i in range(k):
                            for j in range(1 << k):
                                if j >> i & 1:
                                    counts[j] += counts[j ^ (1 << i)]
                        assert counts[-1] == len(row) and counts[0] == 1
                        val = min(F(num, den) for num, den in zip(counts, weights))
                    else:
                        val = F(len(row), weights[-1])
                    degrees[x].append(root(val))
            keep = set()
            for g in groups:
                retained = []
                for x in g:
                    if x not in alive:
                        continue
                    d = degrees[x]
                    assert len(d) == len(alive.intersection(g)) - 1
                    a = prod(len(d) - j for j in range(1, 8))
                    b = prod(cap - 1 - j for j in range(1, 8)) * (len(d) * UNIT) ** 7
                    lo = sum(t[0] for t in d)
                    hi = sum(t[1] for t in d)
                    if lo**7 * a > b:
                        retained.append(x)
                    else:
                        assert hi**7 * a <= b
                if len(retained) >= 9:
                    keep.update(retained)
            if keep == alive:
                break
            alive = keep
            n = sum(comb(len(alive.intersection(g)), 9) for g in groups)
            rounds += 1
            if rounds == 1:
                first = nines - n
        return first, nines - n, rounds

    for cap in caps:
        small = sum(comb(len(g), 9) for g in groups if len(g) <= cap)
        coarse = scan(cap, False)
        fine = scan(cap, True)
        yield (
            cap,
            len(groups),
            sum(map(len, groups)),
            nines,
            *info,
            small,
            *coarse,
            *fine,
            nines - fine[1],
        )


UNIT = 10**15


@lru_cache(None)
def root(x):
    # Decimal is used only to guess a bracket. Both ends are checked exactly.
    with localcontext() as c:
        c.prec = 38
        guess = int((Decimal(x.numerator) / x.denominator) ** (Decimal(1) / 7) * UNIT)
    y = x * UNIT**7
    if guess**7 > y:
        guess -= 1
    if (guess + 1) ** 7 <= y:
        guess += 1
    assert guess**7 <= y < (guess + 1) ** 7
    return guess, guess + int(guess**7 != y)


def audit():
    data = []
    for length, w, mins, depths in CASES:
        for h in depths:
            all_groups = source(length, w, mins, h)
            alphabet = list(map(set, zip(*(x for group in all_groups for x in group))))
            for b in range(4, 1 + max((len(g) - 1).bit_length() for g in all_groups)):
                chosen = [g for g in all_groups if 2 ** (b - 1) < len(g) <= 2**b]
                if chosen:
                    for row in audit_band(alphabet, chosen, CAPS):
                        data.append((len(w) * length, length, h, b, *row))
    assert len(data) == 48 and data == list(read("bin_returns"))
    print(
        "Verified 48 bin layers and thresholds with ordered pairs and exact supports."
    )


def audit_grids():
    data = []
    for m in range(28, 36):
        k = next(j for j in range(m) if 3**j >= 2**m)
        h = 15
        d = 3**k
        g = 1
        while 3 * g <= 2 * ((d + k * d // (3 * 2**m)) // 2**h) + 1:
            g *= 3
        r = d // g
        inv = pow(2 ** (m + h), -1, d)

        def extend(j, v, x, m=m, k=k, d=d):
            # The final height must be the strict minimum on [12,m].
            if j == m:
                if v == k:
                    yield x
                return
            if not v <= k <= v + m - j or 3**v * 2 ** (m - j) <= d:
                return
            for bit in (0, 1):
                yield from extend(j + 1, v + bit, x + (bit << j))

        pieces = [
            x
            for x in range(16)
            if x.bit_count() == 3
            and all(3 ** (x % (2**j)).bit_count() >= 2**j for j in range(1, 5))
        ]
        assert pieces == [7, 11]
        arrays = Counter()
        sizes = Counter()
        n = 0
        steps = set()
        for tail in extend(12, 9, 0):
            n += 1
            for a in pieces:
                block = []
                for y in pieces:
                    for x in pieces:
                        word = tail + a + 16 * x + 256 * y
                        block.append(inv * local_link(word) % d // g)
                assert (
                    len(set(block)) == 4
                    and (block[0] + block[3] - block[1] - block[2]) % r == 0
                )
                steps.add(((block[1] - block[0]) % r, (block[2] - block[0]) % r))
                sizes.update(block)
                for i in range(4):
                    arrays[tuple(block[i ^ j] for j in range(4))] += 1
        assert len(steps) == 1 and sum(arrays.values()) == 8 * n
        for b in range(m):
            zcount = sum(2**b < 2 * t <= 2 ** (b + 1) for t in sizes.values())
            if not zcount:
                continue
            vals = [
                v
                for a, v in arrays.items()
                if all(2**b < 2 * sizes[z] <= 2 ** (b + 1) for z in a)
            ]
            data.append(
                (
                    m,
                    k,
                    h,
                    k - 9,
                    n,
                    len(sizes),
                    max(sizes.values()),
                    b,
                    zcount,
                    len(vals),
                    max(vals, default=0),
                    *(
                        x
                        for j in (2, 9)
                        for x in (
                            sum(v >= j for v in vals),
                            sum(comb(v, j) * factorial(j) for v in vals),
                        )
                    ),
                    *next(iter(steps)),
                )
            )
    assert data == list(read("return_grids")) and len(data) == 35
    print(
        "Checked all 35 array rows from complete words and all four choices of base corner."
    )


def thresholds():
    v = F(".001276")
    target = 2 * (v - F(".001"))
    r = v - target
    b = F(".00012515")
    c7 = F(".00015022")

    def allowance(d):
        gamma = (1 - d) / d
        return (7 * v - c7 - (1 + 56 * gamma) * target / (8 * gamma)) / 49

    s = allowance(DU)
    assert F(".000073632") < s < allowance(DL) < F(".000073634")
    cost = 7 * (b - s)
    assert cost < F(".000361")
    height = F(".00052")
    s2 = 2 * DL - 1 - height
    size = DL - 8 * (1 - DL) - F(".44586")
    tail = 1 - DL + height
    repeats = s2 + r - 8 * b
    assert repeats > F(".89911")
    assert r - 14 * b + 7 * s > -F(".00051268")
    assert s2 + r - 7 * b - tail > 2000 * F(".000424")
    assert size + v - tail > 2000 * F(".000027")
    assert F(".000424") - cost > F(".000063")
    assert 2000 * F(".000424") - cost > F(".847639")
    print(
        "Pair allowance, per-edge loss and bin recurrence",
        *map(float, (s, cost, repeats)),
    )


def price():
    # Earlier binary and ternary certificates and the rank rate are checked
    # by check_pair_transfer.py. Use their rounded upper bounds.
    assert PL < 1 / logs(3)[1] < 1 / logs(3)[0] < PU
    a, b = F(".632267"), F(".615719")

    def loss(t):
        return max(kl(PL, t), kl(PU, t))

    d = entropy(PL, 0)
    assert DL < entropy(PU, 1) < d < DU
    alpha_l, alpha_u = logs(3)
    left = alpha_l * SIG / 3
    right = alpha_u * SIG / 3
    y = PL - (SIG - PL) / left
    assert F(".615") < y < PL
    inc = logs(a / (1 - a))[0] - logs(b / (1 - b))[1]
    slope = d + loss(b) - 1 + F(".000002772") / 4
    assert slope < 0 and inc > 0
    u = d + loss(a) + F(".000891061") / 4 + left * slope - inc * (SIG - PU)
    total = entropy(SIG, 0) + right * entropy(y, 0)
    rank = F("17.39212644")
    assert logs(a / (1 - a))[1] - logs(b / (1 - b))[0] + alpha_u * (1 - DL) / 3 < F(
        ".14"
    )
    assert logs(SIG / (1 - SIG))[1] < 1
    # The row bound plus the projected count decreases no faster
    # than 95*.14+1. The affine rank bound has derivative >12.
    e = F(".00452965") + 36 * loss(F(".5975"))
    v = (
        1
        + 18 * (2 * d - 1)
        + e
        + (F(17, 2) * (1 + F(".000459283")) - e + 36 * loss(F(".6309297")))
        * (alpha_u * SIG - 1)
    )
    assert v < rank
    assert (F(17, 2) - e) * alpha_l > 12
    assert 64 * 12 > 14 * (95 * F(".14") + 1)
    g = (14 * (95 * u + total) + 64 * rank) / 78
    print(
        "Uniform row, sum, grouping and price coefficients",
        *map(float, (u, total, g, 3 * g / 2)),
    )
    assert u < F(".93309079") and total < F("1.268837")
    assert g < F("30.408597") and 3 * g / 2 < F("45.61290")


if __name__ == "__main__":
    thresholds()
    price()
    audit()
    audit_grids()
