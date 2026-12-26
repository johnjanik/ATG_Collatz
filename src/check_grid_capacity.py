"""Independent checks using whole links, intersections of word sets and exact rates."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial
from random import Random

from check_increments import read
from check_pair_transfer import local_link
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from grid_support import solve


def whole(m, n, v, h):
    k = next(t for t in range(m) if 3**t >= 2**m)
    d = 3**k
    g = 1
    while 3 * g <= 2 * ((d + k * d // (3 * 2**m)) // 2**h) + 1:
        g *= 3
    r = d // g
    assert r == 3 ** (v + 5)
    inv = pow(2 ** (m + h), -1, d)

    def allowed(b, w):
        return [
            x
            for x in range(2**b)
            if x.bit_count() == w
            and all(3 ** (x % (2**j)).bit_count() > 2**j for j in range(1, b + 1))
        ]

    left, right = allowed(n, v), allowed(7, 5)

    def ending(i, j, x):
        if i == m:
            if j == k:
                yield x
        elif j <= k <= j + m - i and 3**j * 2 ** (m - i) > d:
            yield from ending(i + 1, j, x)
            yield from ending(i + 1, j + 1, x + 2**i)

    bins = [[] for _ in range(r)]
    base = {}
    for tail in ending(n + 7, v + 5, 0):
        seen = set()
        for x, y in product(left, right):
            z = inv * local_link(tail + x + (y << n)) % d // g
            bins[z].append((x, y))
            seen.add(z)
            if len(seen) == 1:
                first = z
            assert base.setdefault((x, y), (z - first) % r) == (z - first) % r
        assert len(seen) == len(left) * len(right)

    # Obtain shifts by subtracting actual quotients, independent of the local formula.
    def steps(seq, value):
        out = defaultdict(set)
        delta = {}
        for u, t in product(seq, repeat=2):
            if u != t:
                link = local_link(t) - local_link(u)
                z = (value(t) - value(u)) % r
                assert delta.setdefault(link, z) == z
                out[z].add(u)
        assert len(out) == len(delta)
        return out

    one = steps(left, lambda a: base[a, right[0]])
    two = steps(right, lambda a: base[left[0], a])
    for a, b in product(left, right):
        assert base[a, b] == (base[a, right[0]] + base[left[0], b]) % r
    return bins, one, two


@cache
def falling(n, k=7):
    return 0 if n < k else comb(n, k) * factorial(k)


@lru_cache(maxsize=80000)
def quota(weights, need, strong):
    weights = tuple(t for t in weights if t)
    if len(weights) < need:
        return 0
    upper = sum(weights) // need
    if not strong or need == 1:
        return upper
    # Test feasibility of a mass with no single direction contributing twice.
    lo, hi = 0, upper + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if sum(min(t, mid) for t in weights) >= need * mid:
            lo = mid
        else:
            hi = mid
    return lo


@lru_cache(maxsize=60000)
def bounds(a, b, root, across, down, table):
    total = sum(map(sum, table))
    simple = min(root, sum(across) // a, sum(down) // b, total // (a * b))
    out = [simple]
    for strong in (False, True):
        x = tuple(min(c, quota(row, b, strong)) for row, c in zip(table, across))
        y = tuple(min(c, quota(col, a, strong)) for col, c in zip(zip(*table), down))
        out.append(min(root, quota(x, a, strong), quota(y, b, strong)))
    return tuple(out)


def union(masks):
    # Indicator of the union of nine-fold products, keeping intersection coefficients.
    coeff = Counter()
    for mask in sorted(set(masks), key=int.bit_count, reverse=True):
        if mask.bit_count() < 9:
            continue
        step = Counter({mask: 1})
        for other, c in coeff.items():
            agree = mask & other
            if agree.bit_count() >= 9:
                step[agree] -= c
        coeff.update(step)
        coeff = Counter({x: c for x, c in coeff.items() if c})
    return sum(v * falling(x.bit_count(), 9) for x, v in coeff.items())


def layer(bins, one, two, places, quotas):
    r = len(bins)
    pairs = nines = 0
    data = {q: [0] * 5 for q in quotas}
    for z in places:
        words = bins[z]
        # Bits enumerate individual base words, including words with identical prefixes.
        ids = defaultdict(int)
        for i, word in enumerate(words):
            ids[word] |= 1 << i
        lhs = defaultdict(list)
        for shift, letters in one.items():
            assert len(letters) == 1
            if (z + shift) % r in places:
                lhs[next(iter(letters))].append(shift)
        if not lhs:
            continue
        vert = {
            s: sum(mask for (_, w), mask in ids.items() if w in subset)
            for s, subset in two.items()
            if (z + s) % r in places
        }
        for first, dx in lhs.items():
            part = {w: mask for (u, w), mask in ids.items() if u == first}
            allwords = sum(part.values())
            # Rows change the first block. Columns change the second.
            allowed = {s: tuple((z + j + s) % r in places for j in dx) for s in vert}
            cand = []
            for s, mask in vert.items():
                count = (allwords & mask).bit_count()
                scale = sum(allowed[s])
                pairs += scale * falling(count, 2)
                nines += scale * falling(count, 9)
                if count >= 9 and scale:
                    cand.append(s)
            if not cand:
                continue
            for a, b in quotas:
                events = []
                for rr in combinations(range(len(dx)), a):
                    columns = [s for s in cand if all(allowed[s][i] for i in rr)]
                    for group in combinations(columns, b):
                        event = allwords
                        for s in group:
                            event &= vert[s]
                        events.append(event)
                data[a, b][3] += sum(falling(t.bit_count(), 9) for t in events)
                data[a, b][4] += union(events)
            coeff = Counter()
            for u, v in combinations_with_replacement(part.values(), 2):
                mult = (
                    falling(u.bit_count(), 2)
                    if u == v
                    else 2 * u.bit_count() * v.bit_count()
                )
                if not mult or not any(vert[s] & u and vert[s] & v for s in cand):
                    continue
                coeff[tuple(s for s, n in vert.items() if n & u and n & v)] += mult
            for dy, times in coeff.items():
                rows = (falling(allwords.bit_count() - 2),) * len(dx)
                cols = tuple(falling(vert[s].bit_count() - 2) for s in dy)
                table = tuple(
                    tuple(
                        falling((vert[s] & allwords).bit_count() - 2)
                        if allowed[s][i]
                        else 0
                        for s in dy
                    )
                    for i in range(len(dx))
                )
                for a, b in quotas:
                    costs = bounds(a, b, falling(len(words) - 2), rows, cols, table)
                    for j, t in enumerate(costs):
                        data[a, b][j] += times * t
    return pairs, nines, data


def check():
    expected = list(read("grid_capacity"))
    actual = []
    for m in (30, 31, 32, 33):
        n, v, h = (5, 4, 15) if m == 33 else (4, 3, 13)
        bins, horizontal, vertical = whole(m, n, v, h)
        quotas = list(product(range(1, n - 2), range(1, 4)))
        for b in range(4, max(len(words) - 1 for words in bins).bit_length() + 1):
            places = {
                z for z, row in enumerate(bins) if 2 ** (b - 1) < len(row) <= 2**b
            }
            if not places:
                continue
            pairs, nines, data = layer(bins, horizontal, vertical, places, quotas)
            count = sum(len(bins[z]) for z in places)
            base = sum(falling(len(bins[z]), 9) for z in places)
            for a, c in quotas:
                static, plain, trim, copies, exact = data[a, c]
                assert copies >= exact
                assert base >= static >= plain >= trim >= exact
                actual.append(
                    (
                        m,
                        n,
                        h,
                        b,
                        a,
                        c,
                        len(places),
                        count,
                        base,
                        pairs,
                        nines,
                        static,
                        plain,
                        trim,
                        copies,
                        exact,
                    )
                )
                assert actual[-1] == expected[len(actual) - 1], (
                    actual[-1],
                    expected[len(actual) - 1],
                )
        print(f"Verified complete rectangles and quotas at length {m}.", flush=True)
    assert len(actual) == 45 and len(expected) == 45


def three_axes():
    # Small synthetic instances, with no assumption that the pools come from words.
    rng = Random(4063)
    passed = empty = loose = 0
    widths = (2, 3, 3)
    leaves = list(product(*(range(n) for n in widths)))
    root = (-1,) * 3
    masks = list(product((0, 1), repeat=3))

    def restrict(t, m):
        return tuple(x if j else -1 for x, j in zip(t, m))

    faces = {restrict(t, m) for t in leaves for m in masks}
    draws = [sum(1 << i for i in group) for group in combinations(range(10), 7)]
    for i in range(48):
        needs = (1 + i % 2, 1 + i // 2 % 3, 1 + i // 6 % 2)
        pools = {}
        for f in sorted(faces):
            if f != root and rng.randrange(27) == 0:
                continue
            pool = (1 << 10) - 1
            if f != root and rng.randrange(4):
                pool ^= 1 << rng.randrange(10)
            pools[f] = pool
        results, upper = solve(widths, needs, pools)
        # Treat each seven-set separately. Delete whole assignments when
        # their label fiber at any projection lacks enough distinct choices.
        wanted = set()
        restrictions = {t: [restrict(t, m) for m in masks] for t in leaves}
        for draw in draws:
            viable = {
                t
                for t in leaves
                if all((pools.get(f, 0) & draw) == draw for f in restrictions[t])
            }
            while viable:
                by_axis = [defaultdict(set) for _ in widths]
                for t in viable:
                    for j in range(3):
                        by_axis[j][t[:j] + t[j + 1 :]].add(t[j])
                new = {
                    t
                    for t in viable
                    if all(
                        len(by_axis[j][t[:j] + t[j + 1 :]]) >= needs[j]
                        for j in range(3)
                    )
                }
                if new == viable:
                    wanted.add(draw)
                    break
                viable = new
        actual = {
            draw for draw in draws if any(draw & pool == draw for pool in results)
        }
        assert actual == wanted and len(actual) * factorial(7) <= upper
        passed += bool(actual)
        empty += not actual
        loose += len(actual) * factorial(7) < upper
    assert passed and empty and loose
    print(
        "Three-axis cases with and without solutions, strict scalar bounds",
        passed,
        empty,
        loose,
    )


def margins():
    # Entropy, height, and record budgets from Pairs across comparable bins.
    assert 1 / logs(3)[1] > PL and 1 / logs(3)[0] < PU
    d = entropy(PL, 0)
    assert DL < entropy(PU, 1) < d < DU
    assert PU * logs(PU / (1 - PU))[1] < F(".4881")
    w = F(".001276")
    target = 2 * (w - F(".001"))
    r = w - target
    b = F(".00012515")
    g = F(".00052")
    tail = 1 - DL + g
    size = DL - 8 * tail - F(".4417")
    axes = 2000
    early = size + w - DU * tail - F(".4881") * g
    loss = 8 * tail - w
    assert early > F(".05672") and loss < F(".40324")
    assert early / axes > F(".00002836") and loss / axes < F(".00020162")
    s2 = 2 * DL - 1 - g
    assert s2 + r - 7 * b - tail > F(".848")
    assert s2 + r - 8 * b > F(".89911")
    assert 2 * F(".848") > DU + r + F(".054")
    assert 9 * b - r == F(".00040235") and 7 * b - r == F(".00015205")
    floors = [F(t) for t in (".00006529", ".00004009", ".00001489")]
    for j, low in enumerate(floors, 1):
        assert (r - j * loss / axes) / 8 > low
    print(
        "Early choices, cost and three face thresholds",
        float(early),
        float(loss),
        *[float((r - j * loss / axes) / 8) for j in (1, 2, 3)],
    )
    # Old sparse fourth bounds and low-law input as checked in check_pair_transfer.
    a, c = F(".632267"), F(".615719")
    beta, binary = F(".000891061"), F(".000002772")

    def cost(t):
        return max(kl(p, t) for p in (PL, PU))

    al, au = logs(3)
    slope = d + cost(c) - 1 + binary / 4
    gap = logs(a / (1 - a))[0] - logs(c / (1 - c))[1]
    assert slope < 0 and gap > 0
    u = d + cost(a) + beta / 4 + al * SIG / 3 * slope - gap * (SIG - PU)
    # u' > -.14, v' > 12 and derivative of KL(sigma||a) < 1.
    assert logs(a / (1 - a))[1] - logs(c / (1 - c))[0] + au * (1 - DL) / 3 < F(".14")
    assert logs(SIG / (1 - SIG))[1] < 1
    e = F(".00452965") + 36 * cost(F(".5975"))
    assert (F(17, 2) - e) * al > 12 and 64 * 12 > 14 * (96 * F(".14") + F(4, 3))
    v = (
        1
        + 18 * (2 * d - 1)
        + e
        + (F(17, 2) * (1 + F(".000459283")) - e + 36 * cost(F(".6309297")))
        * (au * SIG - 1)
    )
    saving = (beta + 4 * kl(SIG, a, 0)) / 3
    assert saving > F(".00035474")
    rows = au * SIG / 3 + 96 * u - saving
    grouping = (14 * rows + 64 * v) / 78
    print(
        "Rank, row moment, grouping and price coefficients",
        *[float(t) for t in (v, rows, grouping, 3 * grouping / 2)],
    )
    assert u < F(".93309079") and v < F("17.39212644")
    assert (
        rows < F("89.912373")
        and grouping < F("30.408581")
        and 3 * grouping / 2 < F("45.612872")
    )


if __name__ == "__main__":
    margins()
    three_axes()
    check()
