"""Exact conditional counts for Collatz H, plus effective spacing certificates.

Run from the repository root. No external dependencies are needed.
"""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations
from math import comb, lcm
from pathlib import Path

from four_block import future_threshold, threshold
from scatter import limits, unranker

DATA = Path(__file__).resolve().parents[1] / "data"


def floor_sum(n, m, a, b):
    """Sum floor((a*i+b)/m) over 0 <= i < n, including negative b."""
    ans = 0
    while True:
        u, a = divmod(a, m)
        v, b = divmod(b, m)
        ans += u * n * (n - 1) // 2 + v * n
        n, b = divmod(a * n + b, m)
        if not n:
            return ans
        a, m = m, a


def strip(n, a, b, t):
    """Number of integer pairs (h,k) with 1 <= h <= n and |a*h-b*k| <= t."""
    return floor_sum(n, b, a, a + t) - floor_sum(n, b, a, a - t - 1)


def max_weight(m):
    return (7 * m - 1) // 5


def cut_depth(m):
    """Enclose log2(m) by dyadic rationals and certify the floor of its square."""
    q = 32
    while True:
        u = (m**q).bit_length() - 1
        e = (u * u) // (q * q)
        if (u + 1) ** 2 <= (e + 1) * q * q:
            return e
        q *= 2


def candidates(m, e, t=0, v=None):
    """Raw necessary strip count for a common t-bit prefix of the continuation."""
    if v is None:
        v = max_weight(m)
    M = 6**e
    return strip(
        ((1 << m) - 1) // M, 3**v, 1 << (2 * m + max(t - e, 0)), v * 3 ** (v - 1) // M
    )


def ceiling_depth(m):
    e = 1
    while candidates(m, e):
        e += 1
    return e


def lock(m, e):
    """First t with empty strip. None when k=0 remains possible forever."""
    if candidates(m, e) == 0:
        return 0
    if 3 * 6**e <= max_weight(m):
        return None
    lo, hi = e, 3 * m + e + 4
    assert candidates(m, e, hi) == 0
    while lo + 1 < hi:
        t = (lo + hi) // 2
        if candidates(m, e, t):
            lo = t
        else:
            hi = t
    return hi


def lattice_rows():
    for m in range(2, 401):
        e = cut_depth(m)
        yield (
            m,
            max_weight(m),
            e,
            candidates(m, e),
            candidates(m, 48),
            ceiling_depth(m),
            lock(m, e),
            lock(m, 48),
        )


def prefix_rows():
    for m, e in [(126, k) for k in range(1, 33)] + [
        (126, 48),
        (198, 48),
        (200, 48),
        (220, 48),
        (252, 48),
        (300, 48),
        (300, cut_depth(300)),
        (400, cut_depth(400)),
    ]:
        for t in sorted({0, e, *range(36, 2 * m + 1, 36), 2 * m}):
            if t > 2 * m:
                continue
            c = candidates(m, e, t)
            n = ((1 << m) - 1) // (6**e)
            yield m, e, t, n, c, min(c, n) + 1, lock(m, e)


@lru_cache(None)
def radius(m, e, v):
    """Maximum difference of affine offsets before the cut for two surviving
    length-L words of weight v agreeing at the first e bits. No shell used.
    """
    L = 2 * m
    if e >= L:
        return 0
    top = 0
    best = 0
    # top = maximum contribution from ones numbered p,...,v-1.
    lo = max(threshold(e), v - L + e)
    for p in range(v - 1, lo - 1, -1):
        top += 3 ** (v - p - 1) << min(L - v + p, (3**p).bit_length() - 1)
        if p <= e:
            bottom = (3 ** (v - p) - 2 ** (v - p)) << e
            best = max(best, top - bottom)
    return best


def refined(m, e, v, t=0):
    M = 6**e
    return strip(
        ((1 << m) - 1) // M, 3**v, 1 << (2 * m + max(0, t - e)), radius(m, e, v) // M
    )


def refined_rows():
    for m, e in (
        [(126, j) for j in range(26, 32)]
        + [(126, 48)]
        + [(m, 48) for m in range(198, 205)]
        + [(m, cut_depth(m)) for m in range(266, 276)]
    ):
        for v in range(threshold(2 * m), max_weight(m) + 1):
            yield (
                m,
                e,
                v,
                candidates(m, e, v=v),
                radius(m, e, v),
                refined(m, e, v),
                refined(m, e, v, 36),
            )


def word_c(word, length):
    c = 0
    for i in range(length):
        if word >> i & 1:
            c = 3 * c + (1 << i)
    return c


def affine(word, length, x):
    v = word.bit_count()
    y, r = divmod(3**v * x + word_c(word, length), 1 << length)
    assert not r
    return y


def transition(word, length, r, s, M):
    """Quotient addresses x -> y, valid on x + 2^length h -> y + 3^v h."""
    v = word.bit_count()
    A, rem = divmod(3**v * r + word_c(word, length) - (s << length), M)
    if rem:
        return None
    x = (-A * pow(3, -v, 1 << length)) % (1 << length)
    y, rem = divmod(3**v * x + A, 1 << length)
    assert not rem
    assert affine(word, length, r + M * x) == s + M * y
    return x, y


def passing(m):
    """Complete shell H, exact phase boundary states and two equal windows."""
    L = 2 * m
    floor, cont = limits(m)
    count, at = unranker(m, floor)
    limit = future_threshold(m)
    for i in range(count):
        n, v, y = at(i)
        for j in range(m + 1, L + 1):
            d = y & 1
            v += d
            if v < floor[j]:
                break
            y = (3 * y + 1) // 2 if d else y // 2
        else:
            if v > max_weight(m):
                continue
            Y = y
            w = word = 0
            for j in range(1, L + 1):
                d = y & 1
                word += d << (j - 1)
                w += d
                if v + w < cont[j]:
                    break
                y = (3 * y + 1) // 2 if d else y // 2
                if j == m:
                    X = y
                    u = w
            else:
                if w >= limit:
                    assert affine(word, L, Y) == y
                    yield n, v, Y, u, X, w - u, y, word


def group(row, M=6):
    return tuple(x % M if i % 2 == 0 else x for i, x in enumerate(row[:-1]))


def differences(x, y, n):
    return sum(bool((x ^ y) >> (2 * i) & 3) for i in range(n // 2))


@lru_cache(None)
def local_law(n, low, weight, r, s):
    """Two independent local rows. Enforce the full G floor and boundary mod 6.
    Keep the input parity, update the actual ternary state along every branch.
    Return unnormalized counts by mismatch, including the diagonal.
    """
    assert n % 2 == 0

    # Track the actual ternary state through both possible branches.
    def step(q, b):
        return (2 if b else -q) % 3

    @lru_cache(None)
    def links(t, w, q):
        opts = []
        for x in range(4):
            a, b = x & 1, x >> 1
            if t == 0 and a != r % 2:
                continue
            z = w + a + b
            if w + a < low[t] or z < low[t + 1]:
                continue
            if not z <= weight <= z + n - t - 2:
                continue
            end = step(step(q, a), b)
            if t + 2 == n and end != s % 3:
                continue
            opts.append((x, z, end))
        return opts

    dp = {(0, r % 3, 0, r % 3, 0): 1}
    for t in range(0, n, 2):
        tmp = defaultdict(int)
        for (w, q, v, p, d), a in dp.items():
            for x, i, k in links(t, w, q):
                for y, j, l in links(t, v, p):
                    tmp[i, k, j, l, d + (x != y)] += a
        dp = tmp
    links.cache_clear()
    return tuple(
        dp.get((weight, s % 3, weight, s % 3, d), 0) for d in range(1 + n // 2)
    )


def reference(m, signature):
    _, v, r, u, s, w, t = signature
    _, f = limits(m)

    def law(j, h, a, b):
        low = tuple(max(0, x - h) for x in f[1 + j : 1 + j + m])
        return local_law(m, low, u if not j else w, a, b)

    return law(0, v, r, s), law(m, v + u, s, t)


def normalized(hist):
    n = sum(hist.values())
    return {k: Fr(x, n) for k, x in hist.items()}


def condition(hist, m, j):
    """Entry-weighted current mismatch counts."""
    b = (m + 19) // 20
    law = Counter()
    for (x, y), mass in hist.items():
        law[(x, y)[j]] += mass * comb(m - (x if j else 0), b)
    return normalized(law)


def cost_fraction(hist, m):
    b = (m + 19) // 20
    return sum(p * comb(m - x - y, b) for (x, y), p in hist.items()) / (
        sum(hist.values()) * comb(m, b)
    )


def tv(p, q):
    return sum(abs(p.get(k, 0) - q.get(k, 0)) for k in p.keys() | q.keys()) / 2


def shell_comparison(m):
    groups = defaultdict(list)
    for row in passing(m):
        groups[group(row)].append(row)
    actual = Counter()
    ref = Counter()
    cells = merged = 0
    laws = Counter()
    for sig, rows in groups.items():
        if len(rows) < 2:
            continue
        n = 0
        for a, b in combinations(rows, 2):
            if a[6] == b[6]:
                merged += 1
                continue
            x, y = a[-1], b[-1]
            actual[differences(x, y, m), differences(x >> m, y >> m, m)] += 1
            n += 1
        if not n:
            continue
        cells += 1
        laws[reference(m, sig)] += n
    # One common denominator for all reference marginals. This avoids a
    # rational gcd on every term in the outer-product calculation.
    den = lcm(*(sum(p) * sum(q) for p, q in laws))
    for (p, q), n in laws.items():
        scale = n * (den // (sum(p) * sum(q)))
        for x, h in enumerate(p):
            for y, k in enumerate(q):
                if h * k:
                    ref[x, y] += scale * h * k
    ref = {key: Fr(a, den) for key, a in ref.items()}
    assert sum(actual.values()) == sum(ref.values())
    stat = [m, sum(map(len, groups.values())), cells, sum(actual.values()), merged]
    raw = []
    if cells:
        stat.extend(
            [
                float(cost_fraction(actual, m)),
                float(cost_fraction(ref, m)),
                float(tv(normalized(actual), normalized(ref))),
            ]
        )
        for j in range(2):
            a, b = condition(actual, m, j), condition(ref, m, j)
            stat.append(float(tv(a, b)))
            for d in range(m // 2 + 1):
                raw.append((m, j + 1, d, a.get(d, 0), b.get(d, 0)))
    else:
        stat.extend([""] * 5)
    return stat, raw


def save(name, cols, rows):
    with open(DATA / ("conditional_h_" + name + ".csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(rows)


def main():
    save(
        "depths",
        "m V e scheduled_strip fixed48_strip first_empty_e scheduled_lock fixed48_lock",
        lattice_rows(),
    )
    save("prefixes", "m e t max_h raw_strip prefix_cap lock", prefix_rows())
    save(
        "refined",
        "m e v raw_strip max_offset_gap refined_strip refined_prefix36",
        refined_rows(),
    )
    summary = []
    probs = []
    for m in range(10, 27, 2):
        stats, rows = shell_comparison(m)
        print(stats, flush=True)
        summary.append(stats)
        probs += rows
    save(
        "shells",
        "m H nontrivial_cells distinct_terminal_pairs merged_pairs match model_match joint_tv first_marginal_tv second_entry_tv",
        summary,
    )
    save("probabilities", "m window d observed model", probs)


if __name__ == "__main__":
    main()
