"""Independent dynamic program for the minimum mismatch counts in sync_windows.csv."""

from collections import Counter
from fractions import Fraction as F

from check_shared import entropy
from entrance_pasts import read
from entrance_shells import SIDES
from sync_windows import WINDOWS


def weights(n, t):
    bits, weights = [], [0]
    for i in range(t):
        bits.append(n % 2)
        weights.append(weights[-1] + n % 2)
        n = (3 * n + 1) // 2 if n % 2 else n // 2
    return bits, weights, n


def dp(m, x, y):
    t = 2 * m - 69 * m // 100
    a, w, p = weights(x, t)
    b, v, q = weights(y, t)
    assert w[-1] == v[-1]
    if p == q or any(w[i] != v[i] for i in (t // 4, t // 2)):
        return
    den = [3 ** max(i, j) for i, j in zip(w, v)]
    costs = [0]
    for r, s in zip(a, b):
        costs.append(costs[-1] + (r != s))
    # best[i][d] holds (j,3^W) for the largest 2^j / 3^W among intervals
    # ending at or before i with exactly d mismatches. Allow empty at cost 0.
    best = [[(0, 1)] + [None] * costs[-1]]
    one = two = t
    for j in range(1, t + 1):
        cur = best[-1].copy()
        for i in range(j):
            d = costs[j] - costs[i]
            z = den[i]
            if (1 << j) <= z:
                continue
            prev = cur[d]
            if prev is None or (prev[1] << j) > (z << prev[0]):
                cur[d] = (j, z)
            need = den[-1] * z
            if (1 << (j + m)) >= need:
                one = min(one, d)
            if d >= two:
                continue
            for e, r in enumerate(best[i]):
                if e + d >= two:
                    break
                if r is not None and (1 << (r[0] + j + m)) >= need * r[1]:
                    two = d + e
                    break
        best.append(cur)
    return one, two


def verify():
    freq = Counter()
    for m, x, y in (r.values() for r in read(SIDES)):
        pair = dp(m, x, y)
        if pair:
            freq[m, *pair] += 1
    for r in read(WINDOWS):
        assert freq.pop((r["m"], r["one"], r["up_to_two"])) == r["pairs"]
    assert not freq
    assert F("1.31") * entropy(F(2, 13100), 0) < F(".002824")
    assert F("1.31") * entropy(F(35, 13100), 0) < F(".034961")
    print("Independent interval maxima, two-window totals and entropy margins passed")


if __name__ == "__main__":
    verify()
