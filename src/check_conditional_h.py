"""Independent validations for the exact distribution and the strip bounds."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product

import conditional_h as h


def direct(x, length):
    p = w = 0
    weights = []
    for t in range(length):
        u = x % 2
        w += u
        weights.append(w)
        p += u << t
        x = (x + u * (2 * x + 1)) // 2
    return x, p, weights


def check_local():
    # Compare every short transition to direct integral histories.
    for e in range(1, 4):
        M = 6**e
        for length in range(1, 7):
            for r in range(M):
                for q in range(1 << length):
                    n = r + M * q
                    z, x, _ = direct(n, length)
                    s = z % M
                    assert h.transition(x, length, r, s, M) == (q, z // M)
                    assert h.transition(x, length, r, (s + 1) % M, M) is None
                    a, b = q + 2**length, z // M + 3 ** x.bit_count()
                    y, word, _ = direct(r + M * a, length)
                    assert word == x and y == s + M * b
    # The sharp local witnesses are genuine, unbounded positive lifts.
    for e in [1, 2, 3, 17, 18, 48]:
        M = 6**e
        l = 2 * e + 2
        W = 2 * e + 1
        u = ((1 << l) - 1) ^ (1 << (e + 1))
        v = ((1 << l) - 1) ^ (1 << e)
        assert h.word_c(v, l) - h.word_c(u, l) == M
        x = (-h.word_c(u, l) * pow(3, -W, 1 << l)) % (1 << l)
        if x == 0:
            x += 1 << l
        k = (-pow(3, -W, 1 << l)) % (1 << l)
        y = x + k * M
        a, i, _ = direct(x, l)
        b, j, _ = direct(y, l)
        assert (i, j) == (u, v) and x < y and a < b and (a - b) % M == 0
        assert ((b - a) // M << l) == 3**W * k + 1
        for z in range(1, 60):
            for d in range(z + 1):
                assert (2 ** (z - d) - 1) * (3**d - 2**d) < 3 ** (z - 1)


def check_counts():
    for n, a, b, t in product(
        range(1, 11), range(1, 12), range(1, 14), [0, 1, 5, 13, 24]
    ):
        c = sum(
            abs(a * i - b * j) <= t
            for i in range(1, n + 1)
            for j in range(-t // b - 1, (a * i + t) // b + 2)
        )
        assert h.strip(n, a, b, t) == c
    # Compute c-span over all surviving words by exhaustive grouping.
    for m in range(2, 8):
        L = 2 * m
        feasible = []
        for w in range(1 << L):
            v = w.bit_count()
            if v > h.max_weight(m):
                continue
            if all(3 ** ((w % 2**t).bit_count()) >= 2**t for t in range(1, L + 1)):
                feasible.append((w, v, h.word_c(w, L)))
        for e in range(1, L + 1):
            cells = defaultdict(list)
            for w, v, c in feasible:
                cells[v, w % (1 << e)].append(c)
            for v in range(h.threshold(L), h.max_weight(m) + 1):
                best = max(max(a) - min(a) for (z, _), a in cells.items() if z == v)
                assert best == h.radius(m, e, v)
    # A two-vector exclusion independent of floor sums.
    P = 3**176
    B = 2**252
    a, b = 40783920503761, 5299939291003935997557
    c, d = 34287533740759, 4455722868710324555524
    M = 6**31
    assert a * d - b * c == 1
    assert max(a, c) <= ((1 << 126) - 1) // M == 64134349148690 < a + c
    assert 105 * P < M * (P * a - B * b) < 106 * P
    assert 161 * P < M * (B * d - P * c) < 162 * P
    M48 = 6**48
    assert ((1 << 126) - 1) // M48 == 3
    for i, j, k in [(1, 129951687, 8), (2, 259903375, 1), (3, 389855062, 6)]:
        assert j == (i * P + B // 2) // B
        assert abs(i * P - j * B) * M48 > k * 10**28 * P
    assert h.candidates(126, 48) == h.candidates(126, 31) == 0
    assert h.candidates(126, 30) == 26 and h.lock(126, 30) == 36
    assert [h.refined(126, 30, v) for v in range(159, 177)] == [0] * 14 + [1, 1, 4, 13]

    # Independent Euclidean check of the least possible positive strip error.
    def least(A, B, N):
        r, s = A, B
        x, y = 1, 0
        best = B
        while s:
            q, t = divmod(r, s)
            r, s = s, t
            x, y = y, x - q * y
            if abs(x) > N:
                break
            if x:
                best = min(best, r)
        return best

    for fixed, stop in [(True, 198), (False, 270)]:
        for m in range(2, stop + 2):
            e = 48 if fixed else h.cut_depth(m)
            M = 6**e
            n = ((1 << m) - 1) // M
            if not n:
                continue
            V = h.max_weight(m)
            A, B = 3**V, 1 << (2 * m)
            if h.candidates(m, e) == 0:
                assert M * least(A, B, n) > V * 3 ** (V - 1)
                continue
            hits = []
            for v in range(h.threshold(2 * m), V + 1):
                t = h.radius(m, e, v)
                if M * least(3**v, B, n) <= t:
                    hits.append(v)
                assert bool(h.refined(m, e, v)) == (v in hits)
            if m <= stop:
                assert not hits
            else:
                assert hits == [V]
    print("Transition, sharpness, radius, strip and determinant checks passed")


def witness():
    # Full enumeration of every label at m=14, independent of prefix unranking.
    rows = []
    for n in range(2**14, 2**15):
        Y, p, past = direct(n, 28)
        v = past[-1]
        if 5 * v >= 98 or any(3**t < 2**i for i, t in enumerate(past, 1)):
            continue
        X, a, wa = direct(Y, 14)
        Z, b, wb = direct(X, 14)
        u, w = wa[-1], wb[-1]
        if 3 ** (5 * (u + w) + 98) < 2**280:
            continue
        if any(
            3 ** (50 * (v + j)) < 2 ** (50 * (28 + i) - 37 * 14)
            for i, j in enumerate(wa + [u + t for t in wb], 1)
        ):
            continue
        row = (n, v, Y, u, X, w, Z, a + (b << 14))
        rows.append(row)
        sig = h.group(row)
        e = h.transition(p, 28, sig[0], sig[2], 6)
        assert e == (n // 6, Y // 6)
        link = h.transition(row[-1], 28, sig[2], sig[6], 6)
        assert link == (Y // 6, Z // 6)
    assert len(rows) == 38 and sorted(rows) == sorted(h.passing(14))
    pairs = [
        (x, y)
        for x, y in combinations(rows, 2)
        if h.group(x) == h.group(y) and x[6] != y[6]
    ]
    assert len(pairs) == 1
    a, b = pairs[0]
    assert a[:7] == (17887, 19, 77456, 7, 10343, 10, 37282)
    assert b[:7] == (26863, 19, 116318, 7, 15527, 10, 55966)
    sig = h.group(a)
    assert sig == (1, 19, 2, 7, 5, 10, 4)
    assert (
        h.differences(a[7], b[7], 14),
        h.differences(a[7] >> 14, b[7] >> 14, 14),
    ) == (5, 2)
    laws = h.reference(14, sig)
    choices = []
    for j in range(2):
        r, w, s = sig[2 + 2 * j : 5 + 2 * j]
        prior = 19 + 7 * j
        words = []
        # Enumerate on the input side, without using the model DP.
        for x in range(2**14):
            Y = r + 6 * x
            Z, v, ws = direct(Y, 14)
            if Z % 6 != s or ws[-1] != w:
                continue
            if all(
                3 ** (50 * (prior + t)) >= 2 ** (50 * (28 + 14 * j + i) - 37 * 14)
                for i, t in enumerate(ws, 1)
            ):
                words.append(v)
        assert len(words) == len(set(words))
        hist = Counter(h.differences(u, v, 14) for u, v in product(words, repeat=2))
        assert tuple(hist[i] for i in range(8)) == laws[j]
        choices.append(words)
    assert [len(x) for x in choices] == [1163, 174]
    # Canonical lift experiment. Each of the 202,362 possible continuation
    # tuples has exactly one 0 <= q < 2^28. Keep its true final quotient.
    fibers = defaultdict(list)
    Yset = set()
    for x, y in product(*choices):
        word = x + (y << 14)
        q, z = h.transition(word, 28, 2, 4, 6)
        assert q not in Yset
        Yset.add(q)
        assert direct(2 + 6 * q, 28)[:2] == (4 + 6 * z, word)
        fibers[z].append(word)
    assert len(Yset) == 202362 and len(fibers) == 157296
    assert sum(len(v) ** 2 for v in fibers.values()) == 307806
    assert all(
        (h.differences(x, y, 14), h.differences(x >> 14, y >> 14, 14)) != (5, 2)
        for v in fibers.values()
        for x, y in combinations(v, 2)
    )
    hit = laws[0][5] * laws[1][2]
    assert hit == 1785842124 and len(Yset) ** 2 == 40950379044
    assert F(hit, len(Yset) ** 2 - 307806) == F(297640354, 6825011873)
    print("m=14 exhaustive shell, product DP and canonical terminal check passed")


def results():
    def read(key):
        with open(h.DATA / f"conditional_h_{key}.csv") as f:
            return list(csv.DictReader(f))

    assert list(h.lattice_rows()) == [
        tuple(int(x) if x else None for x in r.values()) for r in read("depths")
    ]
    for key, iterable in [("prefixes", h.prefix_rows()), ("refined", h.refined_rows())]:
        assert list(iterable) == [
            tuple(int(x) if x else None for x in r.values()) for r in read(key)
        ]
    p = defaultdict(lambda: [F(0), F(0)])
    for r in read("probabilities"):
        k = int(r["m"]), int(r["window"])
        p[k][0] += F(r["observed"])
        p[k][1] += F(r["model"])
    assert len(p) == 14 and all(a == b == 1 for a, b in p.values())
    for r in read("shells"):
        m = int(r["m"])
        if m <= 18:
            a, _ = h.shell_comparison(m)
            assert list(map(str, a)) == list(r.values())
        if m == 26:
            assert (int(r["H"]), int(r["distinct_terminal_pairs"])) == (27671, 34172)
    # .61 * (h(.226) + .226 log2(3)) < .689, clearing denominators.
    assert (500**500 * 3**113) ** 61 < ((113**113 * 387**387) ** 61 << 34450)
    print("Data tables and step-mass normalization passed")


if __name__ == "__main__":
    check_local()
    check_counts()
    witness()
    results()
