"""Independent checks for conserved families, parity costs and recurrence rates."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from check_increments import read
from check_pair_transfer import local_link
from check_rectangle_pairs import pieces, raw_tables
from check_shared import DL, DU, PL, PU, entropy, logs
from check_triple_forms import equalities, literal_keys, rank
from rectangle_pairs import HISTORIES, TESTS


def rates():
    assert PL < 1 / logs(3)[1] < 1 / logs(3)[0] < PU
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    assert 1 - DU > F(1, 20)
    m, b = 10**6, F("125.15")
    h = DL * m
    J = m - h
    d = 520
    delta = 2 * PU - 1
    for j, e, u, target in [
        (1, 1, F(".24"), 33560),
        (2, 2, F(".23"), 61620),
        (1, 2, F(".24"), 33530),
    ]:
        mgf = 1 + j * delta**3 * u + (j - 1) * delta**2 * u**2
        l = logs(1 + u)[0]
        gain = PL * l + (1 - PL) * logs(1 - u)[0]
        # At most e leading digits per packet can be skipped. Charge
        # every moment factor, even the ones corresponding to skipped bits.
        c = (
            (j * gain - logs(mgf)[1]) * m
            - 20 * e * j * logs(1 + u)[1]
            - (20 * e + 19 * d) * j
        )
        assert c > target, float(c)
        print("Parity cost per million", j, e, float(c))
    g = (1 - DU) / DU
    saving = 8 * g * (7 * (1276 - 7 * b) - F("150.22")) / (1 + 56 * g)
    assert 1276 - saving < F("993.33")
    for j, c in enumerate((0, 33560, 61620)):
        slots = 5 - j
        ell = F("83.27") - F("21.25") * j
        rho = 724 + ell - 3 * j - 6 * b
        fine = h + rho - b - slots * (J + d) + (rho + c) / 19
        full = h + rho + 6 * b - b - (slots + 6) * (J + d) + (rho + 6 * b + c) / 19
        lifted = max(fine, h + rho - b - slots * J)
        joint = lifted + 6 * (b - J)
        assert fine > (697067, 749372, 801388)[j]
        assert full > (394470, 446776, 498791)[j]
        assert lifted > (699664, 749684, 801388)[j]
        assert joint > (400148, 450168, 501872)[j]
        assert 5 * b + F("14.9705") + F("21.25") * j + ell < 724
        raw = (8 - j) * b + F("14.9705") + F("21.25") * j
        assert raw == (F("1016.1705"), F("912.2705"), F("808.3705"))[j]
        print(
            "Rank",
            j,
            "six, twelve, six lifts, twelve lifts",
            *map(float, (fine, full, lifted, joint)),
        )
    four = 724 + F("40.77") - 6 - 7 * b
    bound = h + four - b - 2 * (J + d) + (four + 33530) / 19
    print("Four words for a line", float(bound))
    assert bound > 850340
    assert (724 - 5 * b - F("14.9705")) * 2 / 3 > F("55.51")


def parity_moments():
    # Enumerate biased inputs directly. Test odd slopes of either sign,
    # unequal valuations, all offsets and a second dependent output.
    def weight(x, n):
        r = 0
        for _ in range(n):
            r += x % 2
            x = (3 * x + 1) // 2 if x % 2 else x // 2
        return r

    p = F(63, 100)
    delta = 2 * p - 1
    n = 4
    q = 2**n
    masses = [p ** weight(i, n) * (1 - p) ** (n - weight(i, n)) for i in range(q)]
    assert sum(masses) == 1
    for slopes, u in [
        ([1], F(".24")),
        ([-2], F(".24")),
        ([1, -3], F(".23")),
        ([2, 1], F(".23")),
        ([-4, 2], F(".23")),
    ]:
        tot = 0
        factor = [
            (1 + u) ** weight(i, n) * (1 - u) ** (n - weight(i, n)) for i in range(q)
        ]
        translate = [
            sum(masses[i] * factor[(i + t) % q] for i in range(q)) for t in range(q)
        ]
        diff = [
            sum(masses[i] * masses[(i + t) % q] for i in range(q)) for t in range(q)
        ]
        j = len(slopes)
        skip = max((a & -a).bit_length() - 1 for a in slopes)
        peak = (1 + j * delta**3 * u + (j - 1) * delta**2 * u**2) ** (n - skip) * (
            1 + u
        ) ** (skip * j)
        for offset in product(range(q), repeat=j):
            val = sum(
                pr * prod(translate[(a * t + b) % q] for a, b in zip(slopes, offset))
                for t, pr in enumerate(diff)
            )
            assert val <= peak
            tot += 1
        print("Direct power checks", slopes, tot)


def face_masks(h, keys):
    first, second, mid, row, col = pieces()
    m = mid[HISTORIES[h - 1][0]]
    by_cell = defaultdict(list)
    for i, (y, table, _, _) in enumerate(keys):
        for pair in combinations(sorted(y), 2):
            for r, c in table:
                by_cell[r, c, pair].append(i)
    inv = pow(2**65, -1, 3**33)
    faces = defaultdict(list)
    for (r, c, pair), group in by_cell.items():
        mask = sum(1 << i for i in group)
        for x, z in product(first, pair):
            word = x | (second[z] << 4) | (m << 11) | (row[r] << 31) | (col[c] << 42)
            faces[mask].append((local_link(word) * inv % 3**33) // 3**25)
    return faces


def palette(keys, pairs, height):
    # Use integer links for disjointness and link forms modulo 3^33
    # for the color. Rank zero is the graph left after all exclusions.
    support = defaultdict(int)
    for i, (_, _, links, _) in enumerate(keys):
        for value in links:
            support[value] |= 1 << i
    zero = {}
    for i, (_, _, (x, y, z), _) in enumerate(keys):
        zero[i] = ((1 << len(keys)) - 1) & ~(support[x] | support[y] | support[z])
    other = defaultdict(lambda: defaultdict(int))
    for (i, k), matches in pairs.items():
        forms = [(u, v) for a, u, v, _ in matches if a <= height]
        if not forms:
            continue
        zero[i] &= ~(1 << k)
        zero[k] &= ~(1 << i)
        if all(u == v for u, v in forms):
            color = frozenset(u for u, _ in forms)
            other[color][i] |= 1 << k
            other[color][k] |= 1 << i
    yield 0, zero
    for tag, graph in other.items():
        yield rank(tag), graph


def ids(n):
    while n:
        i = n.bit_length() - 1
        n -= 1 << i
        yield i


def support_masks(graphs, mask, mult):
    # For each vertex, an edge among neighbors gives a triangle. A
    # triangle among neighbors gives a 4-clique. Check from the high end.
    result = [[0, 0, 0] for _ in range(3)]
    edge_counts = [0, 0, 0]
    for j, scope, graph in graphs:
        vertices = scope & mask
        for i in ids(vertices):
            nb = vertices & graph[i]
            if not nb:
                continue
            edge_counts[j] += nb.bit_count() * mult
            result[0][j] |= 1 << i
            rem = nb
            for x in ids(nb):
                rem -= 1 << x
                adj = graph[x] & rem
                if adj:
                    result[1][j] |= 1 << i
                    if any(graph[y] & adj for y in ids(adj)):
                        result[2][j] |= 1 << i
                        break
    return result, edge_counts


def cases():
    old = iter(read("triple_forms"))
    base = iter(read("rectangle_pairs"))
    rows = iter(read("family_frequency"))
    checked = 0
    counts = [0, 0, 0]
    for h in (1, 2):
        raw = raw_tables(h)
        for a, b, n in TESTS:
            reference = next(base)
            keys = list(literal_keys(raw, a, b, n))
            faces = face_masks(h, keys)
            pairs = equalities(keys, 3)
            for height in (1, 2, 3):
                test = next(old)
                assert test[:5] == (h, a, b, n, height)
                stats = [[[0, set(), 0, 0] for _ in range(5)] for _ in range(3)]
                graphs = [
                    (r, sum(1 << v for v in graph), graph)
                    for r, graph in palette(keys, pairs, height)
                ]
                counts_edges = [0, 0, 0]
                for mask, bins in faces.items():
                    seen, twice = support_masks(graphs, mask, len(bins))
                    for j, t in enumerate(twice):
                        counts_edges[j] += t
                    for stage, (x, y, z) in zip(stats, seen):
                        for rec, w in zip(stage, [mask, x, y, z, x & y & z]):
                            if w:
                                rec[0] += len(bins)
                                rec[1].update(bins)
                                rec[2] |= w
                                rec[3] += len(bins) * w.bit_count()
                assert counts_edges == [
                    2 * (test[5] - test[7]),
                    2 * (test[12] + test[13]),
                    2 * test[14],
                ]
                for level, stage in enumerate(stats):
                    row = [h, a, b, n, height, level + 2]
                    for nf, bins, bitset, total in stage:
                        row.extend([nf, len(bins), bitset.bit_count(), total])
                    assert row[6] == reference[14] and row[8:10] == [
                        reference[7],
                        reference[15],
                    ]
                    assert tuple(row) == next(rows), row
                    if row[-4]:
                        counts[level] += 1
                    checked += 1
    assert all(next(it, None) is None for it in (base, old, rows))
    assert counts == [9, 0, 0] and checked == 126
    print(
        "Verified",
        checked,
        "rows using actual links. All three ranks through one key",
        counts,
    )


if __name__ == "__main__":
    rates()
    parity_moments()
    cases()
