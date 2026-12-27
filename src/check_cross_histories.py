"""Whole-link displacement counts, projection identities and rational rates."""

from fractions import Fraction as F
from itertools import groupby, permutations, product
from math import ceil, comb, gcd

from check_increments import read
from check_rectangle_pairs import raw_tables
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from check_stable_bands import tables, verify
from check_triple_forms import literal_keys


def displacement(keys, live):
    # All labels in the archived examples are sorted by signed remainder.
    # Compare the coarser displacement of the three *integer* links. Any
    # merger of fine signatures would reduce the number of classes.
    n = len(live)
    coactive = set(range(n))
    masses = list(live.values())
    rows = []
    for idx, order in enumerate(permutations(range(3))):
        seq = []
        for p, (x, y) in enumerate(live):
            a, b = keys[x][2], keys[y][2]
            diff = tuple(b[j] - a[i] for i, j in enumerate(order))
            seq.append((diff, p))
        repeated = set()
        coll = peak = count = 0
        for _, g in groupby(sorted(seq), lambda z: z[0]):
            bucket = [j for _, j in g]
            count += 1
            peak = max(peak, len(bucket))
            if len(bucket) > 1:
                repeated.update(bucket)
                coll += len(bucket) * (len(bucket) - 1)
        coactive &= repeated
        rows.append(
            (idx, n, count, peak, len(repeated), coll, sum(masses[j] for j in repeated))
        )
    left, right = {}, {}
    for i, j in live:
        left[i] = left.get(i, 0) + 1
        right[j] = right.get(j, 0) + 1
    both = sum(min(left[i], right[j]) > 1 for i, j in live)
    for row in rows:
        yield *row, both, len(coactive), sum(masses[j] for j in coactive)


def check_data():
    saved = iter(read("cross_histories"))
    old = iter(read("stable_bands"))
    total = nonempty = maximum = 0
    for h, cases in [
        (1, [(6, 6, k) for k in (320, 440, 560, 720)] + [(6, 8, 320), (8, 8, 320)]),
        (2, [(6, 6, k) for k in (240, 320, 440)]),
    ]:
        raw = raw_tables(h)
        for a, b, u in cases:
            keys = list(literal_keys(raw, a, b, u))
            for tag, edges, masks, meet, quads, size in tables(keys):
                for r, d in product((1, 2), (1, 2, 4)):
                    case = (h, a, b, u, *tag, r, d)
                    live = {}
                    stats = verify(
                        edges, masks, meet, quads, size, r, d, placements=live
                    )
                    assert next(old) == (*case, *stats)
                    nonempty += bool(live)
                    if case == (1, 6, 6, 320, 0, 0, 2, 2):
                        assert len(edges) == 42734 and len(live) == 31010
                        assert sum(live.values()) == 8549388
                    for wanted in displacement(keys, live):
                        maximum = max(maximum, wanted[3])
                        assert wanted[-3:] == (len(live), 0, 0)
                        if case == (1, 6, 6, 320, 0, 0, 2, 2) and wanted[0] == 0:
                            assert wanted[2:7] == (30828, 3, 358, 376, 105376)
                        got = next(saved)
                        assert got == (*case, *wanted), (got, wanted)
                        total += 1
    assert next(old, None) is None and next(saved, None) is None and total == 468
    assert nonempty == 15 and maximum == 3
    print("Verified", total, "matching rows by grouping whole-link displacements.")


def cost(t):
    return max(kl(p, t) for p in (PL, PU))


def bounds(source):
    # Parse complete blocks in order and verify the integer recurrence.
    src = iter(source)
    final = {}
    for bias, depth, bits, width, first, orders in [
        (63038, 202, 8, 32, 26, (7, 8, 9, 10)),
        (61572, 96, 6, 8, 24, (2,)),
    ]:
        t = F(bias, 10**5)
        f = [ceil(2**19 * (2 * t) ** i * (2 - 2 * t) ** (20 - i)) for i in range(21)]
        assert max(f) < 998244353
        assert (
            sum(comb(20, i) * v * v for i, v in enumerate(f)) < 998244353 * 3221225473
        )
        for r in range(first, depth + 1, bits):
            for q in orders:
                part = []
                for i in range(bits + 1):
                    row = next(src)
                    assert row[:-1] == (q, bias, 20, depth, bits, width, first, r, i)
                    assert row[-1] > 0
                    part.append(F(row[-1], 2 ** (r + 42 * q)))
                ratio = (2 * (t * t + (1 - t) ** 2)) ** q / 2
                last = part[-1]
                if r > first:
                    last = min(last, ratio**bits * final[q])
                value = sum(part[:-1]) + last
                final[q] = F(ceil(2**96 * value), 2**96)
    assert next(src, None) is None
    return final


def matching_tests():
    # Test the exact losses from the fixed subspace of each permutation.
    # For pairs of matchings the residual freedom is one vector per cycle.
    permutations3 = list(permutations(range(3)))

    def components(p, r):
        groups = [{v} for v in range(6)]
        for perm in (p, r):
            for i, j in enumerate(perm):
                merged = groups[i] | groups[3 + j]
                for v in merged:
                    groups[v] = merged
        return len({min(g) for g in groups})

    counts = {}
    for p, r in product(permutations3, repeat=2):
        c = components(p, r)
        counts[c] = counts.get(c, 0) + 1
        # Count the kernel of both displacement maps directly on three values.
        n = 0
        for w in product(range(3), repeat=6):
            n += all(w[i] == w[j + 3] for perm in (p, r) for i, j in enumerate(perm))
        assert n == 3**c
    assert counts == {1: 12, 2: 18, 3: 6}
    assert 10**6 * (1 - DU) + F("62.02") - 552 - 2 > 49552
    assert 2 * 10**6 * (1 - DU) + F("40.77") - 552 - 4 > 99573
    assert 10**6 * (1 - DU) + F("40.77") - 552 - 4 - 520 > 49009
    assert F("83.27") + F("468.73") == 552
    print("Checked the joint fibers of 36 pairs of matchings.")


def short_normals():
    # Primitive plane fibers, including the case of a non-unit second
    # coefficient. The number per complete residue square is exactly t.
    planes = 0
    for t in range(1, 13):
        for a, b in product(range(-t, t + 1), repeat=2):
            if gcd(a, b, t) == 1:
                assert (
                    sum(
                        (a * x + b * y) % t == 0 for x, y in product(range(t), repeat=2)
                    )
                    == t
                )
                planes += 1
    # Form a primitive direction for each pair of independent normals.
    # For each transposition, test the short invariant normal directly.
    normals = [x for x in product(range(-2, 3), repeat=3) if gcd(*x) == 1]
    line_count = 0
    for a, b in product(normals, repeat=2):
        w = [a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3)]
        common = gcd(*w)
        if not common:
            continue
        x, y, z = [v // common for v in w]
        assert max(abs(x), abs(y), abs(z)) <= 8
        for i, j, k in ((x, y, z), (y, z, x), (z, x, y)):
            u, v = k, -(i + j)
            t = gcd(u, v)
            u, v = (u // t, v // t) if t else (1, 0)
            assert max(abs(u), abs(v)) <= 16
            # Swap the first two coordinates after an arbitrary translation.
            assert u * (i + 7) + u * (j - 7) + v * k == 0
        line_count += 1
    print(
        "Checked",
        planes,
        "plane residue counts and",
        line_count,
        "independent pairs of normals.",
    )


def price():
    a, c, tau = F(".632267"), F(".61572"), F(1295, 2048)
    c3 = F(".001409223")
    beta = F(".000891061")
    zeta = F(".00001099")
    binary = F(".000000974")
    assert PU * c3 + 4 * (cost(tau) - kl(PU, a, 0)) < beta
    assert PL * c3 + 4 * (kl(PU, tau, 0) - cost(a)) > F(".000011")
    assert 4 * (logs(tau / (1 - tau))[0] - logs(a / (1 - a))[1]) - c3 > zeta
    al, au = logs(3)
    d = entropy(PL, 0)
    slope = d + cost(c) - 1 + binary / 4
    gap = logs(a / (1 - a))[0] - logs(c / (1 - c))[1]
    assert slope < 0 and gap > 0
    assert (DL - 1) * au / 3 - zeta / 4 - logs(a / (1 - a))[1] + logs(c / (1 - c))[
        0
    ] > F("-.14")
    assert logs(SIG / (1 - SIG))[1] - logs(a / (1 - a))[0] < 1
    u = (
        d
        + cost(a)
        + (beta - zeta * (SIG - PU)) / 4
        + al * SIG / 3 * slope
        - gap * (SIG - PU)
    )
    e = F(".0057842461") + 36 * cost(F(".59805"))
    assert (F(17, 2) - e) * al > 12
    assert 14 * (-96 * F(".14") - F(4, 3)) + 64 * 12 > 0
    v = (
        1
        + 18 * (2 * d - 1)
        + e
        + (F(17, 2) * (1 + F(".000459283")) - e + 36 * cost(F(".6309297")))
        * (au * SIG - 1)
    )
    row = au * SIG / 3 + 96 * u - (beta - zeta * (SIG - PL) + 4 * kl(SIG, a, 0)) / 3
    upper = F(3, 2) * (14 * row + 64 * v) / 78
    print("Uniform price coefficient", float(upper))
    assert upper < F("45.60958987") < F("45.609590")


def certificates():
    rates = {
        7: (".000059828", "1.000059120986", "98.40"),
        8: (".000132982", "1.000129563302", "201.89"),
        9: (".000355985", "1.000332944332", "497.11"),
        10: (".001978636", "1.001472148641", "2141.02"),
        2: (".000000675", "1.000000674514", ".974"),
    }
    al, au = logs(3)
    assert PL * au < 1 < PU * al
    assert DL < entropy(PU, 1) and entropy(PL, 0) < DU
    increments = bounds(read("cross_moments"))
    for q, row in rates.items():
        limit, eta, upper = map(F, row)
        depth = 96 if q == 2 else 202
        assert increments[q] < limit
        assert increments[q] < (eta - 1) * eta ** (depth - 1)
        bias = 0 if q == 2 else 2 * q * cost(F(".63038"))
        rate = 10**6 * (logs(eta)[1] + bias)
        assert rate < upper
        print(
            "Order", q, "increment, rate per million", float(increments[q]), float(rate)
        )

    g = (1 - DU) / DU
    cap = F(rates[8][2])
    b = F("125.15")
    saving = 8 * g * (8 * (1276 - 7 * b) - cap) / (1 + 64 * g)
    critical = 724 - (552 / (8 * g) + cap) / 8
    assert saving > F("288.997") and critical > F("535.04")
    assert 552 - F("288.997") == F("263.003")
    assert 8 * g * (8 * 124 - cap) > F("332.98")
    assert 552 - F("332.98") - F("83.27") == F("135.75")
    print("Key saving, sufficient load", float(saving), float(critical))
    assert PU * logs(PU / (1 - PU))[1] < F(".4881")
    early = (1 - DL) * DL * 10**6 + (DU + F(".4881")) * 520
    mixed = ((1 / (1 - DU) + 1) * 552 + F(rates[9][2])) / 2 - 1276
    for j, upper in enumerate(("5.306", "10.134", "14.963"), 1):
        assert (j * early + mixed) / 10000 < F(upper)
        if j < 3:
            assert (8 - j) * b + F(upper) + j * F("21.25") - 724 == F(
                ("178.606", "79.534")[j - 1]
            )
    for j, lower in enumerate((546023, 596044, 646066)):
        # Bin support of the identity matching for an exceptional pair.
        exponent = (
            10**6 * (DL - (8 - j) * (1 - DL))
            - 8 * 520
            + 724
            - b
            - F("14.9705")
            - F("23.25") * j
        )
        assert exponent > lower
        print("Rank", j, "bin exponent per million", float(exponent))


if __name__ == "__main__":
    matching_tests()
    short_normals()
    certificates()
    price()
    check_data()
