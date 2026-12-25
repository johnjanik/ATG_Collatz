"""Check common translations, ternary cells and integer convolutions directly."""

import csv
import sys
from collections import Counter, defaultdict
from itertools import product

from compatible_middle import constant, words

CASES = [
    (9, 6, 7),
    (9, 6, 4),
    (12, 8, 10),
    (12, 8, 8),
    (19, 12, 18),
    (19, 12, 16),
    (19, 12, 14),
    (19, 12, 12),
    (19, 12, 10),
]
HEADER = [
    "m",
    "k",
    "h",
    "G",
    "groups",
    "words",
    "max_degree",
    "full_M",
    "L_times_T",
    "sum_rho9",
    "max_rho",
    "sum_E2_S",
    "sum_E2_pair",
    "sum_E2_chi",
    "sum_local9",
    "cuts",
    "unique_cuts",
    "max_completions",
]


def completed(group, a, k0, R, chi, rho):
    """Check the fixed set for every cut, retaining multiplicity at finite lengths."""
    unique = peak = 0
    for cut in range(1, a + 1):
        by_weight = defaultdict(set)
        middle = defaultdict(set)
        for w, _ in group:
            head = w % (1 << cut)
            u = head.bit_count()
            by_weight[u].add(constant(head))
            middle[u].add(constant((w % (1 << a)) >> cut))
        direct = Counter()
        multiplicity = 0
        for u, heads in by_weight.items():
            coef = pow(2, cut - a, R)
            bins = Counter((coef * x + c) % R for x in middle[u] for c in chi.values())
            multiplicity = max(multiplicity, max(bins.values()))
            pref = pow(2, -a, R) * 3 ** (k0 - u) % R
            for f in heads:
                for z, n in bins.items():
                    direct[(pref * f + z) % R] += n
        assert direct == rho
        peak = max(peak, multiplicity)
        unique += int(multiplicity == 1)
    return unique, peak


def force(c, delta, w, k, m):
    """Predict the partner bit from either next anchor bit, then replay it."""
    carry = delta
    for i in range(m):
        bit = (c >> i) & 1
        val = (bit + carry) % 2
        assert (1 - bit + carry) % 2 == 1 - val and val == (w >> i) & 1
        if val:
            k -= 1
            carry -= 3**k
        carry = (carry + bit) // 2
    assert k == 0 and carry + (c >> m) == 0


def moment(c, order=9):
    return sum(x**order for x in c.values())


def localized(G, R, mu, F, S, U, rho):
    # Accumulate F_z(t) from each prefix, without a dense R by U table.
    blocks = defaultdict(Counter)
    inv = pow(mu, -1, G)
    for t in range(-2 * U, 2 * U + 1):
        start = inv * t % G
        for a0 in range(start - 2 * G, 2 * G + 1, G):
            shift = (t - mu * a0) // G
            for p, n in F.items():
                blocks[(p - shift) % R][t] += n
    total = 0
    for z, block in blocks.items():
        conv = Counter()
        for t, n in block.items():
            for x in S:
                conv[t + x] += n
        total += moment(conv)
        for t in range(U + 1):
            assert conv[t] >= rho[(z + (t - mu * (inv * t % G)) // G) % R]
        for t, count in conv.items():
            assert count <= sum(
                rho[(z + (t - mu * a0) // G) % R]
                for a0 in range(inv * t % G - 3 * G, 3 * G + 1, G)
            )
    assert (U + 1) * moment(rho) <= total <= 7**9 * (5 * U + 1) * moment(rho)
    return total


def calculate(m, k, h):
    D = 3**k
    A = 1 << (m + h)
    V = (D + k * D // (3 << m)) >> h
    L = 2 * V + 1
    G, j = 1, 0
    while 3 * G <= L:
        j += 1
        G *= 3
    R = D // G
    assert j >= 1 and R >= 2 and D > 4 * V
    inv = pow(A, -1, D)
    groups = defaultdict(list)
    pairs = words(m, k)
    for w, c in pairs:
        b = 1
        while (w >> (m - b)).bit_count() < j:
            b += 1
        groups[b].append((w, c))
    shifts = [A * i % D for i in range(-V, V + 1)]
    pool = {
        q
        for i in range(-2 * V, 2 * V + 1)
        for q in (A * i % D, A * i % D - D)
        if abs(q) < D
    }
    by_c = {c: w for w, c in pairs}
    assert len(by_c) == len(pairs) and len(pool) == 8 * V + 1
    addresses = Counter(c - r for c in by_c for r in shifts)
    degrees = Counter()
    for c in by_c:
        for delta in pool:
            if c + delta in by_c:
                degrees[c] += 1
                if m <= 12:
                    force(c, delta, by_c[c + delta], k, m)
    proxy = L * moment(degrees, 8)
    exact = moment(addresses)
    assert exact <= proxy <= 11**8 * exact
    rho9 = peak = local = es = ep = ech = 0
    cuts = unique = largest = 0
    cells = Counter()
    for b, group in groups.items():
        a = m - b
        mu = 1 << (h + b)
        U = (k * D + 3 * (1 << a) - 1) // (3 << a)
        P, S = set(), set()
        direct = Counter()
        for w, c in group:
            f = constant(w % (1 << a))
            x = constant(w >> a)
            assert G * f + (x << a) == c and 0 <= x <= U
            P.add(f)
            S.add(x)
            y = inv * c % D
            cells[c // D, y // G] += 1
            direct[(mu * (y // G)) % R] += 1
        assert len(P) * len(S) == len(group)
        F = Counter(pow(1 << a, -1, R) * p % R for p in P)
        idx = {x: pow(mu, -1, G) * x % G for x in S}
        chi = {x: (x - mu * idx[x]) // G % R for x in S}
        rho = Counter()
        for x in S:
            for t, n in F.items():
                rho[(t + chi[x]) % R] += n
        assert direct == rho
        u, n = completed(group, a, k - j, R, chi, rho)
        cuts += a
        unique += u
        largest = max(largest, n)
        rho9 += moment(rho)
        peak = max(peak, max(rho.values()))
        e1 = moment(Counter(x + y for x, y in product(S, repeat=2)), 2)
        e2 = moment(
            Counter((x + y, idx[x] + idx[y]) for x, y in product(S, repeat=2)), 2
        )
        e3 = moment(Counter((chi[x] + chi[y]) % R for x, y in product(S, repeat=2)), 2)
        assert e1 <= 2 * e2 <= 2 * e1 and e2 <= e3
        es += e1
        ep += e2
        ech += e3
        if m <= 12:
            local += localized(G, R, mu, F, S, U, rho)
    assert L * moment(cells) <= proxy <= (27**8) * L * moment(cells)
    return (
        m,
        k,
        h,
        G,
        len(groups),
        len(by_c),
        max(degrees.values()),
        exact,
        proxy,
        rho9,
        peak,
        es,
        ep,
        ech,
        local if m <= 12 else -1,
        cuts,
        unique,
        largest,
    )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(calculate(*c) for c in CASES)
