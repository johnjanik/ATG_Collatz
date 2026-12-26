"""Check rectangle counts by direct link division and intersection of key pairs."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import ceil, comb

from check_increments import read
from check_pair_transfer import local_link
from check_seven_returns import prune
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from rectangle_pairs import HISTORIES, PIECES, TESTS


@cache
def pieces():
    def words(n, k, low):
        for x in range(1 << n):
            if x.bit_count() != k:
                continue
            vals = [3 ** (x % (1 << j)).bit_count() << (n - j) for j in range(n + 1)]
            if vals.index(min(vals)) == low:
                yield x

    parts = [sorted(words(*shape), key=local_link) for shape in PIECES]
    assert list(map(len, parts)) == [2, 7, 11433, 30, 30]
    # The profile minima suffice to check every assembled word.
    n = k = 0
    for (length, ones, minimum), options in zip(PIECES, parts):
        assert all(
            3 ** (k + (x % (1 << minimum)).bit_count()) >= 2 ** (n + minimum)
            for x in options
        )
        n += length
        k += ones
    assert (n, k) == (52, 33) and 3**32 < 2**n < 3**k
    return parts


def check_bins():
    xs, ys, ps, rs, cs = pieces()
    d = 3**33
    inv = pow(1 << 65, -1, d)
    g = 3**25
    middle = [(local_link(w) << 11) * 3**13 * inv % d for w in ps]
    suffix = [local_link((r << 31) | (c << 42)) * inv % d for r, c in product(rs, cs)]
    buckets = Counter((a + b) % d // g for a in middle for b in suffix)
    bins = Counter()
    for x, y in product(xs, ys):
        shift = local_link(x | (y << 4)) * inv % 6561
        for i, count in buckets.items():
            bins[(i + shift) % 6561] += count
    assert (len(bins), min(bins.values()), max(bins.values()), sum(bins.values())) == (
        6561,
        21540,
        22374,
        144055800,
    )
    assert sum(v * v for v in bins.values()) == 3163040255700


def raw_tables(h):
    xs, ys, ps, rs, cs = pieces()
    d = 3**33
    v = (d + (11 * d >> 52)) >> 13
    g = 3**25
    assert g <= 2 * v + 1 < 3 * g
    inv = pow(1 << 65, -1, d)

    def bin_of(x, y, p, r, c):
        w = x | (y << 4) | (p << 11) | (r << 31) | (c << 42)
        return inv * local_link(w) % d // g

    base = HISTORIES[h - 1]
    # Whole-word bins determine the 14 destinations and the possible
    # reference suffix cells, independently of the interval search.
    assert (
        len({bin_of(x, y, ps[base[0]], rs[0], cs[0]) for x, y in product(xs, ys)}) == 14
    )
    low = xs[0]
    reference = {}
    for i, j in product(range(30), repeat=2):
        bins = {bin_of(low, ys[0], ps[u], rs[i], cs[j]) for u in base}
        if len(bins) == 1:
            reference[i, j] = bins.pop()
    p_links = [local_link(p) for p in ps]
    common = set(p_links)
    for i in base:
        common &= {t - p_links[i] + p_links[base[0]] for t in p_links}
    assert common == {p_links[base[0]]}
    by_bin = defaultdict(list)
    for i, p in enumerate(ps):
        by_bin[
            inv * local_link(low | (ys[0] << 4) | (p << 11)) * 3**13 % d // g
        ].append(i)

    def changes(words, count):
        a = list(map(local_link, words))
        seen = Counter(x - y for x, y in product(a, repeat=2))
        return [
            [(z - x, j) for j, z in enumerate(a) if seen[z - x] >= count] for x in a
        ]

    y_opts = defaultdict(dict)
    for i, links in enumerate(changes(ys, 2)):
        for dy, j in links:
            y_opts[dy][i] = j
    ro = changes(rs, 6)
    co = changes(cs, 6)
    result = defaultdict(set)
    coordinates = {}
    for dy, translations in y_opts.items():
        i0, j0 = next(iter(translations.items()))
        for i, j in reference:
            z = bin_of(low, ys[i0], ps[base[0]], rs[i], cs[j])
            for (dr, i1), (dc, j1) in product(ro[i], co[j]):
                # The other terms of the word shift a bin by a quotient and at most one carry.
                test = (
                    low
                    | (ys[j0] << 4)
                    | (ps[0] << 11)
                    | (rs[i1] << 31)
                    | (cs[j1] << 42)
                )
                step = (
                    (
                        local_link(test)
                        - local_link(low | (ys[0] << 4) | (ps[0] << 11)) * 3**13
                    )
                    * inv
                    % d
                )
                assert (
                    step % g == (inv * local_link((rs[i1] << 31) | (cs[j1] << 42))) % g
                )
                for target in ((z - step // g) % 6561, (z - step // g - 1) % 6561):
                    for q in by_bin[target]:
                        if not (dy or dr or dc) and q in base:
                            continue
                        if bin_of(low, ys[j0], ps[q], rs[i1], cs[j1]) == z:
                            label = dy, q, dr, dc
                            if label not in coordinates:
                                # Use a literal cell to get link and remainder
                                # differences. Test invariance at all corners.
                                vals = set()
                                for x, (u, v) in product(xs, translations.items()):
                                    lx = local_link(
                                        x
                                        | (ys[u] << 4)
                                        | (ps[base[0]] << 11)
                                        | (rs[i] << 31)
                                        | (cs[j] << 42)
                                    )
                                    ly = local_link(
                                        x
                                        | (ys[v] << 4)
                                        | (ps[q] << 11)
                                        | (rs[i1] << 31)
                                        | (cs[j1] << 42)
                                    )
                                    assert inv * lx % d // g == inv * ly % d // g
                                    vals.add((ly - lx, inv * ly % g - inv * lx % g))
                                assert len(vals) == 1
                                coordinates[label] = vals.pop()
                            result[label].add((i, j))
    return [
        (frozenset(y_opts[u[0]]), frozenset(t), coordinates[u])
        for u, t in result.items()
        if len(t) >= 36
    ]


def direct(tables, a, b, n):
    active = [(y, t, c) for y, t, c in tables if 2 * len(y) * len(prune(t, a, b)) >= n]
    entries = [(y, t) for y, t, _ in active]
    coords = [c for _, _, c in active]

    def primitive(x):
        for p in (2, 3):
            while x and x % p == 0:
                x //= p
        return abs(x)

    small = [
        [min(primitive(a - x), primitive(b - y)) for a, b in coords] for x, y in coords
    ]
    graph = {}
    for i, j in combinations(range(len(entries)), 2):
        y, t = entries[i]
        z, u = entries[j]
        if len(y & z) >= 2 and 2 * len(y & z) * len(t & u) >= n:
            graph[i, j] = prune(t & u, a, b)
    before = stable = 0
    keys = []
    for (i, j), table in graph.items():
        yi, ti = entries[i]
        yj, tj = entries[j]
        for k in range(j + 1, len(entries)):
            if (i, k) not in graph or (j, k) not in graph:
                continue
            yk, tk = entries[k]
            axis = yi & yj & yk
            if len(axis) < 2:
                continue
            common = table & graph[i, k] & graph[j, k]
            factor = 2 * len(axis)
            if factor * len(common) < n:
                continue
            before += 1
            t = prune(ti & tj & tk, a, b)
            assert t <= common
            if factor * len(t) >= n:
                stable += 1
                if factor * len(t) < 2 * n:
                    keys.append(((i, j, k), axis, t))
    roots = 0
    rectangles = defaultdict(list)
    masks = []
    for s, axis, t in keys:
        roots += 2 * len(axis) * len(t)
        masks.append(
            (
                sum(1 << v for v in s),
                sum(1 << v for v in axis),
                sum(1 << (30 * i + j) for i, j in t),
            )
        )
        for y, z in combinations(sorted(axis), 2):
            for cell in t:
                rectangles[y, z, cell].append(s)
    # Each pair gives two first-axis orientations per common root and
    # exactly h-1 choices of second change when h common levels are used.
    root, face, failed = [0] * 3, [0] * 3, [0] * 2
    close = [0] * 3
    meets = []
    for triple, _, _ in keys:
        lows = [min(v) for v in zip(*(small[k] for k in triple))]
        meets.append(
            [
                sum(1 << i for i, d in enumerate(lows) if d <= 1 << bits)
                for bits in (6, 12, 18)
            ]
        )
    for (idx, (s, y, t)), (_, (ss, yy, tt)) in combinations(enumerate(masks), 2):
        h = (y & yy).bit_count()
        if h:
            j = (s & ss).bit_count()
            mass = 2 * h * (t & tt).bit_count()
            root[j] += mass
            face[j] += (h - 1) * mass
            if j == 0 and h > 1 and mass:
                for i, mask in enumerate(meets[idx]):
                    if ss & mask:
                        close[i] += (h - 1) * mass
            if h == 1:
                failed[int(j == 0)] += mass
    good = 0
    for seq in rectangles.values():
        c = Counter()
        for u, v, w in seq:
            c[u] += 1
            c[v] += 1
            c[w] += 1
        good += sum(max(c[u], c[v], c[w]) <= len(seq) // 6 for u, v, w in seq)
    return [
        len(entries),
        before,
        stable,
        len(keys),
        roots,
        root[1],
        root[2],
        root[0],
        *failed,
        4 * len(rectangles),
        4 * sum(map(len, rectangles.values())),
        face[1],
        face[2],
        face[0],
        max(map(len, rectangles.values()), default=0),
        4 * good,
        *close,
    ]


def cases():
    rows = iter(read("rectangle_pairs"))
    for h in range(1, len(HISTORIES) + 1):
        raw = raw_tables(h)
        for a, b, n in TESTS:
            calc = [h, a, b, n, *direct(raw, a, b, n)]
            stored = list(next(rows))
            assert calc == stored, (calc, stored)
        print("Checked whole-word quotients and key pairs for history", h, flush=True)
    assert next(rows, None) is None


def reconstruction():
    # The missing edges of the recovery graph form a matching.
    def matchings(vertices):
        if not vertices:
            yield set()
            return
        x, *tail = vertices
        yield from matchings(tail)
        for j, y in enumerate(tail):
            for m in matchings(tail[:j] + tail[j + 1 :]):
                yield m | {(x, y)}

    count = 0
    for n in (6, 7, 8):
        for missing in matchings(list(range(n))):
            assert any(
                not (set(combinations(t, 2)) & missing)
                for t in combinations(range(n), 3)
            )
            count += 1
    print("Verified all", count, "matchings on six to eight active slots.")

    # Try arbitrary covers in all 56 projections. Decode each fully covered
    # incidence using three successive list indices, keeping the slot order.
    from random import Random

    rng = Random(2026)
    checks = 0
    slots = set(range(8))
    triples = list(combinations(range(8), 3))
    for _ in range(60):
        x = rng.sample(range(21), 8)
        active = set(rng.sample(range(8), rng.randint(6, 8)))
        lists = {}
        witness = {}
        for t in triples:
            i = rng.choice(sorted(set(t) & active))
            witness[t] = i
            lists[t] = sorted({x[i], *rng.sample(range(21), 4)})
        active = set(witness.values())
        pairs = {}
        for t, i in witness.items():
            for j in t:
                if i != j:
                    pairs[frozenset((i, j))] = t
        for t in combinations(sorted(active), 3):
            if all(frozenset(p) in pairs for p in combinations(t, 2)):
                break
        else:
            raise AssertionError("missing recovery triangle")
        known = {j: x[j] for j in slots - set(t)}
        first = witness[t]
        nxt = pairs[frozenset(set(t) - {first})]
        last = (set(t) - {first, witness[nxt]}).pop()
        finish = next(t2 for t2 in triples if witness[t2] == last)
        for tag in (t, nxt, finish):
            j = witness[tag]
            assert j not in known and slots - set(tag) <= known.keys()
            known[j] = lists[tag][lists[tag].index(x[j])]
        assert [known[j] for j in range(8)] == x
        checks += 1
    print("Reconstructed", checks, "assignments through three lists each.")


def margins():
    assert 1 / logs(3)[1] > PL and 1 / logs(3)[0] < PU
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    assert PU * logs(PU / (1 - PU))[1] < F(".4881")
    t = F(".63020")
    c9 = F(".00065179")
    assert F(".00062210") + 18 * max(kl(x, t) for x in (PL, PU)) < c9
    g, b, w, T = map(F, (".00052", ".00012515", ".001276", ".000552"))
    r = w - T
    a = (1 - DL) * DU + (1 + F(".4881") - (1 - DU)) * g
    mixed = ((1 / (1 - DU) + 1) * T + c9) / 2
    cost = 3 * a + mixed - w
    assert a < F(".048288") and mixed < F(".006118")
    assert cost < F(".149705")
    gap = r - 5 * b
    loss = F(".149705") / 20000
    assert gap - 2 * loss > F(".00008327") > 3 * F(".00002775")
    assert gap - 6 * loss > F(".00005333") > 3 * F(".00001777")
    assert gap - 13 * loss > F(".00000094")
    assert 2 * r - 5 * b - 2 * loss > F(".00080727")
    assert 2 * r - 5 * b == F(".00082225")
    # Save the entropy of a relation within one key. For the cross
    # comparisons, each triple can predict at most 2^((9a+beta)m+o(m)) words.
    coeff = F(".000001")
    assert F(".000561") - 8 * coeff > T
    assert 1 - DU > F(".000561")
    assert F(".00002775") - 9 * coeff - F(".000010") > F(".00000870")
    assert F(".00001777") - 9 * coeff - F(".000004") > F(".00000470")
    print(
        "Early cost, mixed excess and six-word loss:",
        float(a),
        float(mixed),
        float(cost),
    )


def price():
    q = 18
    t = F(".59805")
    seed = list(read("rectangle_seed"))
    assert [j for j, v in seed] == list(range(19)) and all(v > 0 for j, v in seed)
    den = 2**19 * (2**20 * 2**34) ** 18
    b = F(sum(v for _, v in seed), den)
    assert b < F(".184451831")
    for n, scale in [(19, 2**17), (20, 2**19)]:
        f = [ceil(scale * (2 * t) ** j * (2 - 2 * t) ** (n - j)) for j in range(n + 1)]
        assert max(f) < 998244353
        assert sum(comb(n, i) * v * v for i, v in enumerate(f)) < 998244353 * 3221225473
    assert PU * logs(PU / (1 - PU))[1] < F(".4881")
    ratio = (2 * (t * t + (1 - t) ** 2)) ** q / 2
    prev = 19
    start, stop = 26, 236
    source = list(read("rectangle_rank"))
    assert [tuple(row[:-1]) for row in source] == [
        (18, 59805, 20, stop, 7, 64, start, r, i)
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
        if v == 124:
            assert b < F(".046087469")
    print("Order-18 bound at", stop, float(b))
    assert b < F(".015555426")
    eta = F("1.00491482148")
    rate = F(".007073221")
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
    old = F(".00423579") + 36 * kl(PL, F(".5975"), 0)
    assert e < F(".1250092531") < F(".12611075") < old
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
        v < F("17.390743")
        and row < F("89.912373")
        and grouping < F("30.407446")
        and 3 * grouping / 2 < F("45.611168")
    )


if __name__ == "__main__":
    margins()
    reconstruction()
    price()
    check_bins()
    cases()
