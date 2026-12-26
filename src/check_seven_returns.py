"""Whole-word checks, independent table pruning, and rational rate certificates."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import ceil, comb

from check_increments import read
from check_pair_transfer import local_link
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from seven_returns import BANDS, HISTORIES, TESTS
from six_returns import TESTS as SIX


@cache
def words():
    """Enumerate all 40,800 words, then divide the whole signed links directly."""

    def permitted(n, low, tail):
        for x in range(1 << n):
            if x.bit_count() != 8 or (tail and (x % 16 != 15 or x.bit_length() != n)):
                continue
            heights = [3 ** (x % (1 << i)).bit_count() << (n - i) for i in range(n + 1)]
            if heights.index(min(heights)) == low:
                yield x

    prefix = sorted(permitted(12, 0, False), key=local_link)
    r = list(permitted(12, 0, True))
    c = list(permitted(13, 12, True))
    assert (len(prefix), len(r), len(c)) == (85, 16, 30)
    d = 3**24
    assert d > 2**37 > d // 3
    v = (d + 24 * d // (3 << 37)) // 16
    g = 1
    while 3 * g <= 2 * v + 1:
        g *= 3
    assert g == 3**22
    data, lookup = defaultdict(list), {}
    for (k, x), p, q in product(enumerate(prefix), r, c):
        w = x + (p << 12) + (q << 24)
        assert all(3 ** (w % (1 << i)).bit_count() >= 1 << i for i in range(38))
        z, u = divmod((pow(2**41, -1, d) * local_link(w)) % d, g)
        l, m = local_link(p), local_link(q)
        data[z].append((k, l, m, u))
        lookup[k, l, m] = z, u
    assert len(lookup) == 40800
    return (
        list(map(local_link, prefix)),
        list(map(local_link, r)),
        list(map(local_link, c)),
        data,
        lookup,
    )


def direct(history):
    first, r, c, data, lookup = words()
    # Verify that a first-link translation is impossible even before requiring
    # agreement in the bin. Both remaining first links are allowed to repeat.
    assert (
        sum(
            all(first[i] + x - first[history[0]] in first for i in history)
            for x in first
        )
        == 1
    )
    sr = Counter(x - y for x, y in product(r, repeat=2))
    sc = Counter(x - y for x, y in product(c, repeat=2))
    tables = defaultdict(set)
    inside = {}
    bins = set()
    size = 0
    for i, j in product(r, c):
        selected = [lookup[k, i, j] for k in history]
        if len({x for x, _ in selected}) > 1:
            continue
        z = selected[0][0]
        bins.add(z)
        size += 1
        low, high = min(u for _, u in selected), max(u for _, u in selected)
        for k, l, m, u in data[z]:
            if k in history and l == i and m == j:
                continue
            if sr[l - i] < 4 or sc[m - j] < 4 or sr[l - i] * sc[m - j] < 32:
                continue
            key = (k, l - i, m - j)
            assert inside.setdefault(key, low <= u <= high) == (low <= u <= high)
            tables[key].add((i, j))
    return (
        size,
        len(bins),
        {k: frozenset(t) for k, t in tables.items() if len(t) >= 32},
        inside,
    )


def prune(t, a, b):
    """One simultaneous sweep per round on literal sets of pairs."""
    while len(t) >= a * b:
        rows, cols = zip(*t)
        L, R = Counter(rows), Counter(cols)
        ok = frozenset((x, y) for x, y in t if L[x] >= b and R[y] >= a)
        if ok == t:
            return t
        t = ok
    return frozenset()


def check_sevens():
    stored = iter(read("seven_returns"))
    for h, pattern in enumerate(HISTORIES, 1):
        size, bins, t, inner = direct(pattern)
        # A mate following the two suffix pieces at every placement, with its
        # signed low label between the extrema of the seven, changes no test.
        extra = {k for (k, i, j), inside in inner.items() if i == j == 0 and inside}
        assert extra == ({78}, {65}, {7, 78}, set())[h - 1]
        assert all(len(t[k, 0, 0]) == size for k in extra)
        saturated = 0
        for a, b in TESTS:
            bands = [n for n in BANDS if n >= a * b]
            singles = {k: prune(z, a, b) for k, z in t.items()}
            options = [k for k, z in singles.items() if len(z) >= bands[0]]
            totals = {n: Counter() for n in bands}
            mates = {n: Counter() for n in bands}
            for x, y in combinations(options, 2):
                common = singles[x] & singles[y]
                if len(common) < bands[0]:
                    continue
                # Start the joint check with raw columns, not their pruned versions.
                final = prune(t[x] & t[y], a, b)
                assert final <= common
                for n in bands:
                    if n > len(common):
                        break
                    hist = totals[n]
                    hist["intersect"] += 2
                    hist["bound"] += 2 * len(common)
                    if n <= len(final):
                        hist["stable"] += 2
                        hist["in"] += 2 * (inner[x] and inner[y])
                        hist["moves"] += 2 * len(final) * (len(final) - 1)
                        for w in final:
                            mates[n][w, x] += 1
                            mates[n][w, y] += 1
            for n in bands:
                pots = [z for z in singles.values() if len(z) >= n]
                before = Counter(w for z in pots for w in z)
                hist = totals[n]
                d = Counter()
                for (w, _), v in mates[n].items():
                    d[w] += v
                anchors = Counter(w for w, _ in mates[n])
                assert all(anchors[w] <= v for w, v in before.items())
                equal = all(anchors[w] == v for w, v in before.items() if v >= 2)
                if extra:
                    assert equal
                saturated += equal
                actual = [
                    h,
                    a,
                    b,
                    n,
                    size,
                    bins,
                    len(pots),
                    len(pots) * (len(pots) - 1),
                    hist["intersect"],
                    hist["stable"],
                    hist["in"],
                    sum(v * (v - 1) for v in before.values()),
                    hist["bound"],
                    sum(d.values()),
                    len(d),
                    max(anchors.values(), default=0),
                    max(d.values(), default=0),
                    max(mates[n].values(), default=0),
                    sum(v * (v - 1) for v in anchors.values()),
                    hist["moves"],
                ]
                row = list(next(stored))
                assert row == actual, (row, actual)
        assert saturated == (18, 18, 18, 4)[h - 1]
        print(
            "Verified seven-word history",
            h,
            "with full anchor counts in",
            saturated,
            "cases",
            flush=True,
        )
    assert next(stored, None) is None


def check_sixes():
    stored = iter(read("six_returns"))
    for h in (1, 2):
        _, _, tables, _ = direct(HISTORIES[h - 1][:6])
        for a, b, n in SIX:
            items = [t for t in tables.values() if len(prune(t, a, b)) >= n]
            edges = {}
            for x, y in combinations(range(len(items)), 2):
                p = items[x] & items[y]
                if len(p) >= n:
                    p = prune(p, a, b)
                    if len(p) >= n:
                        edges[x, y] = p
            cnt = provisional = keys = mass = 0
            by_row = defaultdict(list)
            for (x, y), t in edges.items():
                for z in range(y + 1, len(items)):
                    if (x, z) not in edges or (y, z) not in edges:
                        continue
                    cnt += 1
                    u = t & edges[x, z] & edges[y, z]
                    if len(u) < n:
                        continue
                    provisional += 1
                    mass += len(u)
                    full = prune(items[x] & items[y] & items[z], a, b)
                    assert full <= u
                    if len(full) >= n:
                        keys += 1
                        for w in full:
                            by_row[w].append((x, y, z))
            # For each first triple, count possible seconds meeting it in j slots.
            distinct = two = one = maximum = square = total = largest = 0
            for seq in by_row.values():
                vertices = Counter(i for t in seq for i in t)
                pairs = Counter(e for t in seq for e in combinations(t, 2))
                total += len(seq)
                square += len(seq) ** 2
                maximum = max(maximum, max(vertices.values()))
                largest = max(largest, len(seq))
                for x, y, z in seq:
                    d2 = pairs[x, y] + pairs[y, z] + pairs[x, z] - 3
                    d1 = vertices[x] + vertices[y] + vertices[z] - 3 - 2 * d2
                    distinct += len(seq) - d2 - d1 - 1
                    two += d2
                    one += d1
            assert not (distinct % 2 or one % 2 or two % 2)
            row = list(next(stored))
            actual = [
                h,
                a,
                b,
                n,
                len(items),
                len(edges),
                cnt,
                provisional,
                keys,
                mass,
                total,
                len(by_row),
                largest,
                maximum,
                square,
                one // 2,
                two // 2,
                distinct // 2,
            ]
            assert row == actual, (row, actual)
        print("Verified six-word history", h, flush=True)
    assert next(stored, None) is None


def comparisons():
    assert 1 / logs(3)[1] > PL and 1 / logs(3)[0] < PU
    d = entropy(PL, 0)
    assert DL < entropy(PU, 1) < d < DU
    w, r, b, g = map(F, (".001276", ".000724", ".00012515", ".00052"))
    T = w - r
    assert 2 * (w - F(".001")) == T and 6 * b - r == F(".0000269")
    assert r - 5 * b == F(".00009825")
    assert 2 * r - 5 * b == F(".00082225")
    low = r - F(".00015022") / 2 - T * d / (2 * (1 - d))
    avg = r - F(".00015022") / 2 - 3 * T * d / (8 * (1 - d))
    assert low > F("-.00459021") and avg > F("-.00328044")
    assert low - 2 * b > F("-.00484051") and avg - 2 * b > F("-.00353074")
    seven = 7 * DL - 6 - 6 * g
    assert seven + r - 3 * b > F(".6469171")
    early = seven + r - 2 * b - (1 - DL + g)
    assert early > F(".5964778")
    assert early / 100 + low - 2 * b > F(".0011242")
    assert early / 100 + avg - 2 * b > F(".0024339")
    c = DL - 8 * (1 - DL + g) - F(".4417") + w - DU * (1 - DL + g) - F(".4881") * g
    cost = 8 * (1 - DL + g) + F(".4417") - w
    assert c > F(".05672") and cost < F(".84494")
    assert c / 20000 > F(".000002836")
    for j, cut in enumerate((".00009825", ".00005600", ".00001375")):
        assert r - 5 * b - j * cost / 20000 >= F(cut)
    print(
        "Seven-slot thresholds and face costs",
        float(low),
        float(avg),
        float(c),
        float(cost),
    )


def price():
    q = 18
    t = F(".5975")
    seed = list(read("seven_seed"))
    assert [j for j, v in seed] == list(range(19)) and all(v > 0 for j, v in seed)
    den = 2**19 * (2**20 * 2**34) ** 18
    b = F(sum(v for _, v in seed), den)
    assert b < F(".157778623")
    for n, scale in [(19, 2**17), (20, 2**19)]:
        f = [ceil(scale * (2 * t) ** j * (2 - 2 * t) ** (n - j)) for j in range(n + 1)]
        assert max(f) < 998244353
        assert sum(comb(n, i) * v * v for i, v in enumerate(f)) < 998244353 * 3221225473
    assert PU * logs(PU / (1 - PU))[1] < F(".4881")
    ratio = (2 * (t * t + (1 - t) ** 2)) ** q / 2
    prev = 19
    for name, stop, start in [("seven_rank", 124, 26), ("completion_rank", 236, 131)]:
        source = list(read(name))
        assert [tuple(row[:-1]) for row in source] == [
            (18, 59750, 20, stop, 7, 64, start, r, i)
            for r in range(start, stop + 1, 7)
            for i in range(8)
        ]
        for j in range(0, len(source), 8):
            part = source[j : j + 8]
            v = part[0][-3]
            assert v - prev == 7
            prev = v
            u = [F(row[-1], 2 ** (v + 42 * q)) for row in part]
            val = sum(u[:7]) + min(u[7], ratio**7 * b)
            b = F(ceil(2**96 * val), 2**96)
        print("Order-18 bound at", stop, float(b))
        assert b < (F(".019107205") if stop == 124 else F(".005861985"))
    eta = F("1.002940335")
    rate = F(".00423579")
    assert b < (eta - 1) * eta**235 and logs(eta)[1] < rate

    def cost(t):
        return max(kl(p, t) for p in (PL, PU))

    a, c = F(".632267"), F(".615719")
    beta, binary = F(".000891061"), F(".000002772")
    al, au = logs(3)
    d = entropy(PL, 0)
    slope = d + cost(c) - 1 + binary / 4
    gap = logs(a / (1 - a))[0] - logs(c / (1 - c))[1]
    assert slope < 0 and gap > 0
    u = d + cost(a) + beta / 4 + al * SIG / 3 * slope - gap * (SIG - PU)
    e = rate + 36 * cost(t)
    assert (F(17, 2) - e) * al > 12
    v = (
        1
        + 18 * (2 * d - 1)
        + e
        + (F(17, 2) * (1 + F(".000459283")) - e + 36 * cost(F(".6309297")))
        * (au * SIG - 1)
    )
    row = au * SIG / 3 + 96 * u - (beta + 4 * kl(SIG, a, 0)) / 3
    grouping = (14 * row + 64 * v) / 78
    print("Ranks, grouping, price", float(v), float(grouping), float(3 * grouping / 2))
    assert (
        v < F("17.391835")
        and row < F("89.912373")
        and grouping < F("30.408342")
        and 3 * grouping / 2 < F("45.612513")
    )


if __name__ == "__main__":
    comparisons()
    price()
    check_sevens()
    check_sixes()
