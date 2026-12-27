"""Whole-link check of directed loss bands and exact entropy-rate enclosures."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import ceil, comb

from check_family_frequency import ids, palette
from check_increments import read
from check_rectangle_pairs import raw_tables
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from check_triple_forms import equalities, literal_keys


def tables(keys):
    # Compress rectangles with identical sets of available keys, retaining
    # multiplicity. A union or intersection never separates such rectangles.
    cells = defaultdict(int)
    sizes = []
    for i, (u, z, _, _) in enumerate(keys):
        for a, t in product(combinations(sorted(u), 2), z):
            cells[a, t] |= 1 << i
        sizes.append((comb(len(u), 2), len(z)))
    freq = defaultdict(int)
    for signature in cells.values():
        freq[signature] += 1
    masks = [0] * len(keys)
    by_size = defaultdict(int)
    for j, (g, w) in enumerate(freq.items()):
        for i in ids(g):
            masks[i] |= 1 << j
        by_size[w] |= 1 << j

    @cache
    def size(x):
        return sum(k * (x & m).bit_count() for k, m in by_size.items())

    assert [size(x) for x in masks] == [u * z for u, z in sizes]

    rank, graph = next(palette(keys, equalities(keys, 1), 1))
    assert rank == 0
    bands = defaultdict(list)
    for i, ng in graph.items():
        for j in ids(ng):
            meet = masks[i] & masks[j]
            if not meet:
                continue
            u, z = sizes[i]
            v, t = sizes[j]
            b = comb(len(keys[i][0] & keys[j][0]), 2)
            a = len(keys[i][1] & keys[j][1])
            assert size(meet) == a * b
            if 4 * a * a >= z * t and 4 * b * b >= u * v:
                # Determine each half-open dyadic band by exact products.
                h = l = 0
                while a << (h + 1) <= z:
                    h += 1
                while b << (l + 1) <= u:
                    l += 1
                bands[h, l].append((i, j))
    for tag, edges in sorted(bands.items()):
        m = [masks[i] & masks[j] for i, j in edges]
        # Take the two right vertices first. Require within-side color.
        incoming = defaultdict(int)
        lookup = {e: i for i, e in enumerate(edges)}
        for x, y in edges:
            incoming[y] |= 1 << x
        quads = []
        for y, v in incoming.items():
            for z in ids(graph[y] >> (y + 1)):
                z += y + 1
                common = v & incoming.get(z, 0)
                for x in ids(common):
                    for w in ids(common & ((1 << x) - 1) & graph[x]):
                        e, f, g, h = (
                            lookup[x, y],
                            lookup[w, y],
                            lookup[x, z],
                            lookup[w, z],
                        )
                        if m[e] & m[h]:
                            quads.append(
                                (e, f, g, h, max(size(m[t]) for t in (e, f, g, h)))
                            )
        yield tag, edges, masks, m, quads, size
    size.cache_clear()


def verify(edges, masks, m, quads, size, demand, den, *, placements=None):
    # Count missing support by unions and pairwise intersections of split
    # masks. When a split fails its own quota it is gone permanently.
    area = [size(x) for x in m]
    n_grids = len(quads)
    current = list(m)
    first = None
    while True:
        union = [0] * len(m)
        repeated = [0] * len(m)
        accepted = []
        for a, b, c, d, minimum in quads:
            v = current[a] & current[b] & current[c] & current[d]
            if not v or size(v) * den < minimum:
                continue
            accepted.append((a, b, c, d, minimum))
            for j in (a, b, c, d):
                repeated[j] |= v & union[j]
                union[j] |= v
        trial = union if demand == 1 else repeated
        support = defaultdict(int)
        for i, (x, y) in enumerate(edges):
            if size(trial[i]) * 2 < area[i]:
                trial[i] = 0
            support[0, x] |= trial[i]
            support[1, y] |= trial[i]
        thin = {t for t, s in support.items() if size(s) * 4 < size(masks[t[1]])}
        for i, (x, y) in enumerate(edges):
            if (0, x) in thin or (1, y) in thin:
                trial[i] = 0
        if first is None:
            first = sum(t > 0 for t in trial)
        if trial == current:
            live = [e for e, t in zip(edges, trial) if t]
            if placements is not None:
                placements.update(
                    (e, 4 * size(t)) for e, t in zip(edges, trial, strict=True) if t
                )
            return (
                len(edges),
                4 * sum(area),
                n_grids,
                first,
                len(live),
                len({x for x, y in live}),
                len({y for x, y in live}),
                4 * sum(map(size, trial)),
                len(accepted),
            )
        current, quads = trial, accepted


def check_data():
    table = iter(read("stable_bands"))
    n = 0
    for h, bands in [
        (1, [(6, 6, k) for k in (320, 440, 560, 720)] + [(6, 8, 320), (8, 8, 320)]),
        (2, [(6, 6, k) for k in (240, 320, 440)]),
    ]:
        raw = raw_tables(h)
        for a, b, lo in bands:
            keys = list(literal_keys(raw, a, b, lo))
            for tag, edges, masks, m, quads, size in tables(keys):
                for d, den in product((1, 2), (1, 2, 4)):
                    wanted = (
                        h,
                        a,
                        b,
                        lo,
                        *tag,
                        d,
                        den,
                        *verify(edges, masks, m, quads, size, d, den),
                    )
                    got = next(table)
                    assert got == wanted, (got, wanted)
                    n += 1
    assert next(table, None) is None
    print(
        "Verified", n, "bands and quotas from whole links and rectangle multiplicities."
    )


def harmonic_deletions():
    """Check support charges with interleaved unmarked deletions.

    One history has six distinct placements above three literal pairs.
    A word may recur after intervening deletions from other words.
    """
    labels = (0, 0, 0, 1, 1, 2)
    size = len(labels)
    harmonic = sum(F(1, k) for k in range(1, size + 1))
    trials = 0
    for order in permutations(range(size)):
        # Record the two costs just before each deletion in the full order.
        costs = []
        for i, x in enumerate(order):
            live = [labels[t] for t in order[i:]]
            costs.append((len(live), len(set(live)), live.count(labels[x])))
        for mask in range(1, 1 << size):
            # The marked subset need not form an interval in this order.
            last, literal, histories = {}, 0, 0
            for i in sorted(ids(mask)):
                total, choices, multiplicity = costs[i]
                last[labels[order[i]]] = choices
                histories += F(1, total)
                literal += F(1, choices * multiplicity)
            assert sum(F(1, v) for v in last.values()) <= harmonic
            assert histories <= harmonic and literal <= harmonic**2
            trials += 1
    print("Verified changing conditional support on", trials, "marked deletion orders.")


def cost(t):
    return max(kl(p, t) for p in (PL, PU))


def moments():
    qdata = {
        7: (".000068158", "1.000067458147", "105.33"),
        8: (".000147164", "1.000143957669", "216.83"),
        9: (".000381696", "1.000361178810", "531.28"),
        10: (".003179348", "1.002253154256", "3258.40"),
    }
    source = list(read("band_moments"))
    assert [x[:-1] for x in source] == [
        (q, 63050, 20, 154, 8, 16, 26, r, i)
        for r in range(26, 155, 8)
        for q in qdata
        for i in range(9)
    ]
    t = F(".63050")
    f = [ceil(2**19 * (2 * t) ** i * (2 - 2 * t) ** (20 - i)) for i in range(21)]
    assert max(f) < 998244353
    assert sum(comb(20, i) * v * v for i, v in enumerate(f)) < 998244353 * 3221225473
    b = {}
    for j in range(0, len(source), 9):
        q, r = source[j][0], source[j][-3]
        u = [F(row[-1], 2 ** (r + 42 * q)) for row in source[j : j + 9]]
        assert min(u) > 0
        ratio = (2 * (t * t + (1 - t) ** 2)) ** q / 2
        val = sum(u[:8]) + (u[8] if r == 26 else min(u[8], ratio**8 * b[q]))
        b[q] = F(ceil(2**96 * val), 2**96)
    for q, bounds in qdata.items():
        limit, eta, price = map(F, bounds)
        c = 10**6 * (logs(eta)[1] + 2 * q * cost(t))
        print("Order", q, "increment, rate per million", float(b[q]), float(c))
        assert b[q] < limit and b[q] < (eta - 1) * eta**153 and c < price
    return {q: F(bounds[2]) for q, bounds in qdata.items()}


def projections(costs):
    alpha, au = logs(3)
    assert PL * au < 1 < PU * alpha
    assert DL < entropy(PU, 1) and entropy(PL, 0) < DU
    g = (1 - DU) / DU
    b = F("125.15")
    w = 1276
    q = 8
    cap = 8 * g * (q * (w - 7 * b) - costs[q]) / (1 + 8 * q * g)
    critical = w - 552 - (552 / (8 * g) + costs[q]) / q
    print("Key saving, sufficient load", float(cap), float(critical))
    assert cap > F("287.55") and critical > F("533.174")
    assert 552 - F("287.55") == F("264.45")
    assert PU * logs(PU / (1 - PU))[1] < F(".4881")
    early = (1 - DL) * DL * 10**6 + (DU + F(".4881")) * 520
    mixed = ((1 / (1 - DU) + 1) * 552 + costs[9]) / 2 - w
    for j, budget in enumerate(("0", "5.307", "10.136", "14.9705")):
        if j:
            delta = (j * early + mixed) / 10000
            print("Projected change overhead for", 9 - j, "slots", float(delta))
            assert delta < F(budget)
        if j in (1, 2):
            residual = (8 - j) * b + F("21.25") * j - (w - 552)
            assert residual + F(budget) == F(["178.607", "79.536"][j - 1])
            assert residual + F("14.9705") == F(["188.2705", "84.3705"][j - 1])
            load = (7 - j) * b + F(budget) + F("21.25") * j
            scale = 8 * g * (8 * (w - load) - costs[8]) / (1 + 64 * g)
            assert 552 - scale < F(["188.41", "112"][j - 1])
            assert 1 / (1 + 64 * (1 - DL) / DL) > F(".228")


def price():
    a, c, tau = F(".632267"), F(".615719"), F(1295, 2048)
    c3 = F(".001409223")
    beta = F(".000891061")
    zeta = F(".00001099")
    binary = F(".000002772")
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
    assert upper < F("45.60959378") < F("45.609594")


if __name__ == "__main__":
    projections(moments())
    price()
    harmonic_deletions()
    check_data()
