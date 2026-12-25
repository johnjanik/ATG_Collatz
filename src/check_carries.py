"""Check signed block bounds, terminal lifts, multiwindow arithmetic and rates."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, floor, isqrt, prod
from subprocess import check_output

from carry_pressure import (
    BINARY_DEPTH,
    BINARY_TILT,
    ROOT,
    SCALE,
    array_bound,
    pairs,
    schedule,
    weights,
)
from check_increments import exact_moments, read
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs, pressure
from primitive_moments import SCALE as OLD_SCALE
from primitive_moments import convolution, next_trit, primitive
from shared_digits import parity, words
from strip_certificate import DEPTH, RADIX, TILT, seed
from terminal_arrays import LENGTHS, parameters, support
from trit_certificate import UNIT


def check_signed():
    rows = list(read("carry_pressure"))
    assert [j for j, a, b in rows] == list(range(-1, 20))
    bounds = {j: F(a, b) for j, a, b in rows}
    gain = []
    saved = []
    prev = None
    total = 0
    for i, l, t, b in schedule():
        assert len(gain) == i and l >= 2 and F(".5") < t < 1
        total += F(1, l)
        term = logs(t / (1 - t))
        new = logs(bounds[i])[1] / (b * l)
        old = logs(pressure(t, l))[0] / l
        assert new < old
        saved.append(old - new)
        gain.append(9 * (1 + logs(1 - t)[0] + PL * term[0]) - new - (1 - DL))
        if prev is not None:
            assert prev - 9 * PU * term[1] - F(8, l) > F(".000016")
        prev = 9 * PL * term[0]
    assert len(gain) == 20 and total < F(".998786")
    rho = PU * logs(SIG / (1 - SIG))[1]
    assert rho - prev - F(8, 390) < F(".14245")
    a, b, c = sum(gain[:15]), sum(gain[15:19]) / 4, gain[19]
    assert a > F("1.74439") and b > F(".02093") and c > F(".01469")
    j = logs(3)[1] * SIG - entropy(SIG, 1)
    assert entropy(SIG, 1) > F("15.23") * j
    assert DU < 19 * (1 - DU)
    # q/J is bounded using the entropy tangent at p.
    xmax = logs(3)[1] * SIG - 1
    slope = PL * logs(PL / (1 - PL))[0]
    assert xmax / (1 - DU + (1 + slope) * xmax) < F(".13")
    assert a + b * F(".23") + c * F(".87") - F(".14245") * F(".13") > F("1.743")
    ratio = DL / (1 - DL) - 15
    critical = a + b * ratio + c
    assert critical > F("1.8424")
    assert 1 + (7 - critical) * (1 - DL) < F("1.25812")
    assert sum(saved[:15]) + ratio / 4 * sum(saved[15:19]) + saved[-1] > F(".235")
    print(
        "Twenty carry bounds passed. Critical T9 exponent < 1.25812. Uniform log E coefficient <= 6.257 J."
    )
    return bounds[-1]


def check_loss():
    for delta, u, lower in [(".29", ".84", ".1899"), (".04", ".96", ".0583")]:
        d, t = F(delta), F(u)
        beta = (PL - d * t) / (1 - d)
        assert F(".5") < beta < PL < t
        loss = (
            (9 - 8 * d) * (1 - DU)
            - d * (1 - entropy(t, 1))
            - 9 * (1 - d) * (1 - entropy(beta, 1))
        )
        assert loss > F(lower)
    # One prescribed path pays for atypical weights across the windows.
    d, t = F(".049"), F(".96")
    beta = (PL - d * t) / (1 - d)
    rare = DL - d * entropy(t, 0) - (1 - d) * entropy(beta, 0)
    missing = 8 * (1 - DL - d)
    assert d < 1 - DU and missing < F(".00836") and rare > F(".023")
    assert missing - rare < -F(".0146")
    # The shorter alignment passes all three empirical tests.
    d = F(".04")
    beta_lo, beta_hi = ((x - d * t) / (1 - d) for x in (PL, PU))
    assert F(".5") < beta_lo < beta_hi < t
    assert 72 * (1 - d) * beta_lo * (1 - beta_lo) < F("16.34")
    assert entropy(beta_hi, 1) * (1 - DU - d) > F(".0096")
    rare = DU - d * entropy(t, 1) - (1 - d) * entropy(beta_hi, 1)
    assert rare < F(".019") and (F(".001") + rare) / 8 < F(".0025")
    print("Shared prefix lower bounds and the disjoint-window budget passed.")


def check_windows():
    # Two disjoint windows, two free slots, and a fixed complement.
    # Tabulate completions jointly and compare to the product of the
    # conditional multinomials for the two windows.
    positions = ((0, 1, 2), (5, 6))
    for known in (0, 1, 25, 36, 67, 127):
        counts = Counter()
        for sequence in product(range(4), repeat=5):
            tables = []
            j = 0
            for window in positions:
                table = [0] * 8
                for i in window:
                    table[4 * ((known >> i) & 1) + sequence[j]] += 1
                    j += 1
                tables.append(tuple(table))
            counts[tuple(tables)] += 1
        for tables, count in counts.items():
            assert count * prod(factorial(v) for tab in tables for v in tab) == prod(
                factorial(sum(tab[:4])) * factorial(sum(tab[4:])) for tab in tables
            )
    for r in range(1, 9):
        for rarity in (F(0), F(".02"), F(".1")):
            cost = F(r, 8) * (F(".001") + rarity)
            net = cost - F(r, 8) * rarity
            assert net / (1 - F(8 - r, 8)) == F(".001")
    print("Two-window conditional counts and all eight rarity corrections passed.")


def check_rectangles(binaries):
    for bits in range(1, 5):
        n = 1 << bits
        tilt = F(".613")
        vals = [parity(x, bits).bit_count() for x in range(n)]
        a = [(2 * tilt) ** w * (2 - 2 * tilt) ** (bits - w) for w in vals]
        for l in (2, 3):
            direct = sum(
                (sum(prod(a[(x + t) % n] for t in (0, *ts)) for x in range(n)) / n) ** 9
                for ts in product(range(n), repeat=l - 1)
            ) / n ** (l - 1)
            upper = array_bound(bits, tilt, l)
            assert direct <= upper < direct + F(1, 10**12)
            if bits > 1:
                assert direct < pressure(tilt, l) ** bits
        if binaries:
            u = weights(bits, tilt)
            m = [u[w] for w in vals]
            assert pairs(bits, tilt) == [
                sum(y * m[(j + t) % n] for j, y in enumerate(m))
                for t in range(n // 2 + 1)
            ]
        # Rows and columns can have different unit multipliers on different
        # edges. Compare the reflected rectangle inequality with direct sums.
        f = [int(v == bits // 2) for v in vals]
        count = mixed = 0
        for x, y, t, s in product(range(n), repeat=4):
            count += f[(x + t) % n] * f[(x + s) % n] * f[(y + t) % n] * f[(y + s) % n]
            mixed += (
                f[(3 * (x + t) + 1) % n]
                * f[(9 * (x + s) + 4) % n]
                * f[(y + t) % n]
                * f[(3 * (y + s) + 3) % n]
            )
        assert mixed <= count
    print("Exact array powers, carry signs and affine changes checked directly.")


def finite_counts(m, k, h, w, n):
    # Walk all binary inputs. Construct S by forward composition, then
    # compute additive energies on three different groups.
    b = m - h
    q = 1 << b
    masks = []
    constants = []
    for x in range(q):
        t = x
        weight = w
        mask = 0
        for j in range(b):
            if t % 2:
                mask += 1 << j
                weight += 1
                t = (3 * t + 1) // 2
            else:
                t //= 2
            if 3**weight < 1 << (h + j + 1):
                break
        else:
            if weight == k:
                masks.append(mask)
                constants.append(q * t - 3 ** (k - w) * x)
    assert set(zip(masks, constants)) == set(support(m, k, h, w))
    assert len({x % q for x in constants}) == len(constants)

    # Unordered pairs generate both signed differences.
    def scores(vals, mod=None):
        c = Counter()
        for u, v in combinations(vals, 2):
            if mod:
                c[(u - v) % mod] += 1
                c[(v - u) % mod] += 1
            else:
                c[u ^ v] += 2
        assert not c[0]
        return sum(v**9 for v in c.values()), sum(comb(v, 9) for v in c.values())

    xor, _ = scores(masks)
    low, low9 = scores(constants, q)
    full, full9 = scores(constants, 1 << (n - h))
    return len(masks), xor, low, full, low9, full9


def check_high_digits(m, k, h, w, n):
    # Fix low column one at zero. The difference of the two forced
    # high digits must be constant across all nine rows (Section 7).
    base = 1 << (m - h)
    high = 1 << (n - m)
    vals = {s % base: s for _, s in support(m, k, h, w)}
    frequencies = Counter()
    for x, sx in vals.items():
        a1 = (sx - x) // base
        for y, sy in vals.items():
            if x == y:
                continue
            t = (y - x) % base
            a2 = (sy - x - t) // base
            frequencies[t, (a2 - a1) % high] += 1
    return sum(v**9 for v in frequencies.values())


def check_arrays():
    rows = list(read("terminal_arrays"))
    assert [row[:5] for row in rows] == [r for m in LENGTHS for r in parameters(m)]
    for m, k, h, w, n, size, x, y, z, q, r in rows:
        assert 3 ** (w - 1) < 1 << h <= 3**w
        assert 3 << (n - 1) <= (k + 3) * 3**k < 3 << n
        assert 0 < z <= y and 0 <= r <= q
        if m <= 230 or (m, k) == (280, 178):
            assert (size, x, y, z, q, r) == finite_counts(m, k, h, w, n)
        if m <= 200:
            assert check_high_digits(m, k, h, w, n) == z
        if (m, k) == (280, 178):
            assert F(".08728") < F(z, y) < F(".08729")
            assert F(".08565") < F(r, q) < F(".08566")
    print(
        f"Verified {len(rows)} terminal families. Replayed offsets through 230 and at (280,178)."
    )


def check_paths():
    # Reconstruct all terminal hits for a coarse class with actual nine-tuples.
    m, k, h = 12, 8, 5
    D = 3**k
    q = 1 << m
    n = ((k + 3) * D // 3).bit_length()
    V = (D + k * D // (3 * q)) >> h
    N = 1 << n
    R0 = 1 << h
    M = 1 << (n - h)
    rows = words(m, k)
    tables = defaultdict(set)
    for x, c in rows:
        prefix = x % R0
        w = parity(x, h).bit_count()
        t = prefix
        for _ in range(h):
            t = (3 * t + 1) // 2 if t % 2 else t // 2
        P = R0 * t - 3**w * prefix
        S = (c - 3 ** (k - w) * P) // R0
        assert c == 3 ** (k - w) * P + R0 * S and 0 <= S < M
        tables[prefix].add(S)
    groups = defaultdict(list)
    for v in range(-V, V + 1):
        z, r = divmod((q << h) * v, D)
        for x, c in rows:
            groups[(c - r) % N].append((v, x))
    assert max(map(len, groups.values())) >= 9
    direct = Counter()
    for a in range(R0):
        for v in range(-V, V + 1):
            z, r = divmod((q << h) * v, D)
            x0 = (z - pow(D, -1, R0) * a) % R0
            w = parity(x0, h).bit_count()
            R = 3 ** (k - w)
            t = x0
            for _ in range(h):
                t = (3 * t + 1) // 2 if t % 2 else t // 2
            P = R0 * t - 3**w * x0
            offset, rem = divmod(R * P - r - a, R0)
            assert rem == 0
            assert (offset + pow(R0, -1, R) * a + q * v) % R == 0
            for S in tables[x0]:
                direct[a + R0 * ((S + offset) % M)] += 1
    assert direct == Counter({u: len(row) for u, row in groups.items()})
    # Check the integer near-equalities used in the multiwindow theorem.
    disjoint = shared_digits = 0
    ends = {x: (D * x + c) // q for x, c in rows}
    for u, vs in groups.items():
        A = (-pow(D, -1, q) * u) % q
        paths = []
        for v, x in vs:
            y = A + ((q << h) * v) // D
            assert x == y % q
            w = 0
            path = []
            for s in range(m):
                path.append((w, y))
                w += y % 2
                y = (3 * y + 1) // 2 if y % 2 else y // 2
            paths.append((v, path, ends[x]))
        for (v, P, t), (v2, Q, t2) in combinations(paths, 2):
            U = (q << h) * (v - v2)
            # Endpoints here are the integers before reduction modulo 2^m.
            assert (t - t2 - R0 * (v - v2)) % D == 0
            for c in range(k + 1):
                assert ((t - t2) % 3**c == 0) == ((v - v2) % 3**c == 0)
            if (t - t2) % 3 == 0 and (v - v2) % 2 == 0:
                shared_digits += 1
            first_end = None
            for s, ((w, x), (z, y)) in enumerate(zip(P, Q)):
                if w != z:
                    continue
                W = (1 << s) * 3 ** (k - w) * (x - y)
                assert W and abs(U - W) * 3 <= (k + 3) * D
                length = 0
                while s + length < m and (P[s + length][1] - Q[s + length][1]) % 2 == 0:
                    length += 1
                assert W % ((1 << (s + length)) * 3 ** (k - w)) == 0
                if length and first_end is None:
                    first_end = s + length
                elif length and s > first_end:
                    disjoint += 1
                # Equality in the real form is exactly a common suffix.
                assert (U == W) == (length == m - s)
                if U == W:
                    assert (t - t2) % 3 ** (k - w) == 0
    assert disjoint > 0 and shared_digits > 0
    print(
        "Coarse hits, pair identities and binary/ternary label congruences passed at (12,8,5)."
    )


def fourth_root_upper(x):
    return F(isqrt(isqrt(floor(x * 10**48))) + 1, 10**12)


def check_strip(binary, binaries):
    assert UNIT == 1 << 59 and RADIX == 1 << 17 and DEPTH == 21
    assert 3**DEPTH < RADIX**2
    assert 2 * (1 + F(700000, UNIT)) + 2 < 5
    assert RADIX * 5 < 700000
    assert 700000 * (2 + F(700000, UNIT)) + 2 < 2000000
    error = F(3, 10**10)
    assert DEPTH * ((1 - TILT) ** 64 + F(4000004, UNIT) / TILT) < error
    entries = list(read("strip_moments"))
    assert len(entries) == DEPTH
    exact = exact_moments(TILT, 4, 4)
    for i, (*params, c) in enumerate(entries, 1):
        assert tuple(params) == seed(i) and c > 0 and c % 2 == 0
        if i <= 4:
            assert abs(exact[i - 1] - F(c, UNIT**2)) < F(1, 10**7)
    if binaries:
        # Run in segmented mode from depth five. Compare with the full
        # orbit and with direct cyclic convolution of a probability table.
        spec = "".join(" ".join(map(str, seed(i))) + "\n" for i in range(1, 8))
        raw = check_output([ROOT / "build/strip_small"], text=True, input=spec)
        arr = [OLD_SCALE]
        for j, line in enumerate(raw.splitlines(), 1):
            arr = next_trit(arr, TILT)
            a, energy = map(int, line.split(","))
            assert a == j
            via_mass = F(primitive(convolution(arr, arr)), OLD_SCALE**4)
            assert abs(via_mass - F(energy, UNIT**2)) < F(1, 10**7)
            assert abs(entries[j - 1][-1] - energy) < UNIT**2 // 10**8
        assert j == 7
    assert 2 * 3 ** (DEPTH - 1) < 300**4
    ternary = (fourth_root_upper(F(c, UNIT**2)) + 300 * error) ** 4
    assert BINARY_DEPTH == 20 and 2**BINARY_DEPTH == 32**4
    dyadic = (fourth_root_upper(binary) + F(32, SCALE)) ** 4
    c2, c3 = F(".000011"), F(".0020075")
    assert logs(1 + dyadic)[1] < c2 and logs(1 + ternary)[1] < c3
    lam = BINARY_TILT
    assert F(".5") < lam < PL < TILT
    assert c3 + 4 * logs(lam * (1 - TILT) / (TILT * (1 - lam)))[1] < 0
    b4 = F(".001267")
    assert PU * c3 + 4 * kl(PL, TILT) < b4
    dl = DU + kl(PU, lam)
    u = (4 * dl - 1 + (3 * b4 + c2) / 4) / 3
    w = 31 * u + DU * (1 + F(31, 285) + F(64, 95))
    print(
        f"Fourth rates checked. U exponent < {float(u):.9f} (rounded), price rate {float(3 * w / 2):.9f} (rounded)."
    )
    assert u < F(".933592") and 3 * w / 2 < F("45.95191")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    binary = check_signed()
    check_loss()
    check_windows()
    check_rectangles(args.binaries)
    check_arrays()
    check_paths()
    check_strip(binary, args.binaries)
