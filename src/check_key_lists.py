"""Independent triangle and grid counts, arithmetic margins and projection checks."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod

from check_family_frequency import ids, palette
from check_increments import read
from check_joint_support import joint_average
from check_rectangle_pairs import raw_tables
from check_shared import DL, DU, PL, PU, entropy, logs
from check_triple_forms import equalities, literal_keys
from key_lists import stable_lists


def rates():
    assert PL < 1 / logs(3)[1] < 1 / logs(3)[0] < PU
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    m, height = 10**6, 520
    jlo, jhi = (1 - DU) * m, (1 - DL) * m
    tl, th = jlo / (m - jlo), jhi / (m - jhi - height)
    assert F(".05268") < tl <= th < F(".05271")
    a0 = -logs(1 - PU)[0]
    assert DU < a0 < F("1.43804")
    gamma = (1 - DU) / DU
    cap = F("282.67")
    assert cap < 8 * gamma * (7 * (1276 - 7 * F("125.15")) - F("150.22")) / (
        1 + 56 * gamma
    )
    base = 9 * DL * m - 8 * (m + height) - 441700 + 1276
    largest = (9 * DU - 8) * jhi + (9 * a0 - 8) * height + 552
    assert base > F("105015.67") and largest < F("30626.47")
    assert base - largest > F("74389.2")
    assert base - largest - 64 * 1000 > 10389
    assert base - F("125.15") - 11 * 5000 > 49890
    for rank, n, u0, u1, u2, c, early, tail, full in [
        (0, 1, "0", "0", "0", 0, 144367, 145050, 151880),
        (1, 2, ".237", ".2269", ".2476", 34080, 95402, 95504, 100308),
        (2, 1, ".2369", ".2269", ".237", 63738, 46441, 45961, 48728),
    ]:
        s = 3 - rank
        ell = F("83.27") - F("21.25") * rank

        def gain(u, k, length, runs, h, excess=0, rank=rank, s=s):
            # Lower enclosure at v=p*length. 'excess' adds zero bits.
            u = F(u)
            if not rank:
                return 0
            l, f = (rank + 1) * (k + 1), rank + k + 1
            la = logs(joint_average(rank, k, u))[1]
            lp, lm = logs(1 + u), logs(1 - u)
            rate = l * (PL * lp[0] + (1 - PL) * lm[0]) - la - f * (1 - DL)
            assert rate > 0
            assert l * (lp[0] - lm[1]) > f * logs(PU / (1 - PU))[1]
            g = length * rate - runs * rank * l * lp[1] - k * rank * (runs * rank + h)
            slope = la - l * lm[0] - f * (-logs(1 - PL)[1] - 1)
            assert s * (-logs(1 - PL)[1]) - 3 + slope / k + rank > 0
            return g - excess * slope

        gp = gain(u0, n, jlo, 1 + th, height)
        gt = gain(u1, n, jlo, 1, height, height)
        g20 = gain(u2, 1, m, 20, 19 * height)
        assert g20 >= c
        xp = (gp + tl * 724 + (n - 1) * cap) / n if rank else cap
        xt = (gt - F("10.8") + (n - 1) * cap) / n if rank else cap
        common = 3 * rank + 552 - ell
        e = common + s * DU * jhi + 3 * height - xp
        t = common + s * (DU * jhi + a0 * height) - xt
        total = (
            common + s * jhi + 3 * height - max(cap, (724 + ell - 3 * rank + c) / 19)
        )
        print(
            "Rank",
            rank,
            "early, terminal, total, parity",
            *(round(float(x), 6) for x in (e, t, total, g20)),
        )
        assert e < early and t < tail and total < full
        assert early + th * tail < (152014, 100437, 48865)[rank]


def triangle_counts(keys, graph, denominator):
    # Encode a support by a pair of immutable sets. Unlike the generator,
    # visit each triangle just once, updating all three of its edges.
    shapes = {}
    tags = []
    for y, z, _, _ in keys:
        shape = frozenset(combinations(sorted(y), 2)), frozenset(z)
        tags.append(shapes.setdefault(shape, len(shapes)))
    shape_list = list(shapes)
    cell_ids = {
        x: i for i, x in enumerate(sorted(set().union(*(s[1] for s in shapes))))
    }
    change_ids = {x: i for i, x in enumerate(combinations(range(7), 2))}

    @cache
    def meet(a, b):
        y, z = shape_list[a]
        u, v = shape_list[b]
        r, t = y & u, z & v
        if not r or not t:
            return None
        if denominator**2 * len(r) ** 2 < len(y) * len(u) or denominator**2 * len(
            t
        ) ** 2 < len(z) * len(v):
            return None
        return r, t

    @cache
    def overlap(a, b, c):
        y, z = meet(a, b)
        u, v = shape_list[c]
        r, t = y & u, z & v
        area = len(r) * len(t)
        if not area:
            return 0, 0, False
        cells = sum(1 << cell_ids[x] for x in t)
        mask = sum(cells << (change_ids[p] * len(cell_ids)) for p in r)
        return area, mask, 2 * len(r) >= len(y) and 2 * len(t) >= len(z)

    later = defaultdict(set)
    stats = {}
    for i, mask in graph.items():
        for k in ids(mask >> (i + 1)):
            k += i + 1
            pair = meet(tags[i], tags[k])
            if pair:
                later[i].add(k)
                stats[i, k] = [prod(map(len, pair)), 0, 0, False]
    count = area_sum = 0
    for i, adj in list(later.items()):
        for k in adj:
            for t in adj & later[k]:
                r, mask, half = overlap(tags[i], tags[k], tags[t])
                if r:
                    count += 1
                    area_sum += r
                    for p, q, flag in (
                        (i, k, half),
                        (i, t, overlap(tags[i], tags[t], tags[k])[2]),
                        (k, t, overlap(tags[k], tags[t], tags[i])[2]),
                    ):
                        entry = stats[p, q]
                        entry[1] |= mask
                        entry[2] = max(entry[2], r)
                        entry[3] |= flag
    total = [0] * 11
    for size, union, best, ok in stats.values():
        covered = union.bit_count()
        assert best <= covered <= size
        for idx, val in enumerate(
            (
                1,
                covered > 0,
                covered == size,
                best == size,
                2 * best >= size,
                ok,
                4 * size,
                4 * covered,
                4 * best,
            )
        ):
            total[idx] += val
    total[9:] = [count, 4 * area_sum]
    meet.cache_clear()
    overlap.cache_clear()
    return total


def projections():
    # With three early coordinates and two terminal cells check every
    # projection on cyclic windows of size two, including correlated masks.
    cube = list(product(range(2), repeat=3))
    for mask in range(1, 256):
        roots = [x for i, x in enumerate(cube) if mask >> i & 1]
        sizes = [len({(x[i], x[(i + 1) % 3]) for x in roots}) for i in range(3)]
        assert prod(sizes) >= len(roots) ** 2
        for second in range(256):
            size = mask.bit_count() + second.bit_count()
            terminal = 1 + bool(second)
            early = (mask | second).bit_count()
            assert size <= early * terminal
            union = [x for i, x in enumerate(cube) if (mask | second) >> i & 1]
            areas = [len({(x[i], x[(i + 1) % 3]) for x in union}) for i in range(3)]
            assert prod(areas) * terminal**2 >= size**2
    # For each simultaneous list on a 2-by-2 table, summing counts on
    # either projection has to recover the actual common support.
    for edges in product(range(1, 16), repeat=3):
        common = edges[0] & edges[1] & edges[2]
        if not common:
            continue
        for cuts in ((3, 12), (5, 10)):
            cells = [c for c in cuts if c & common]
            assert sum((common & c).bit_count() for c in cells) == common.bit_count()
            assert all(all(c & e for e in edges) for c in cells)
    print("Cyclic projections and both orders of conditioning checked.")


def deletion_checks():
    # Compare the degree iteration with the union of all valid subsets.
    def subsets(s):
        for k in range(len(s) + 1):
            for group in combinations(s, k):
                yield set(group)

    def direct(s, quota):
        total, per_cell, per_early = quota
        return set().union(
            *(
                u
                for u in subsets(s)
                if len(u) >= total
                and all(
                    sum(b == t for a, b in u) >= per_cell
                    and sum(a == x for a, b in u) >= per_early
                    for x, t in u
                )
            )
        )

    cube = list(product(range(3), repeat=2))
    for root in subsets(cube):
        for q in ((1, 2, 2), (6, 2, 2), (3, 1, 3), (5, 3, 2)):
            assert stable_lists({(0,): root}, {1: q})[(0,)] == direct(root, q)
    subsets2 = list(subsets(list(product(range(2), repeat=2))))
    limits = {1: (2, 1, 1), 2: (2, 2, 1), 3: (1, 1, 1)}
    for a, b, c in product(subsets2, repeat=3):
        words = a, b, c
        raw = {
            t: set.intersection(*(words[i] for i in t))
            for k in (1, 2, 3)
            for t in combinations(range(3), k)
        }
        result = stable_lists(raw, limits)
        checked = {}
        for t, s in raw.items():
            inherited = s.copy()
            for r, u in checked.items():
                if set(r) < set(t):
                    inherited.intersection_update(u)
            checked[t] = direct(inherited, limits[len(t)])
        assert result == checked
    print("Verified 2048 single tables and 4096 families of sublists by subset search.")


def grid_counts(keys, graph):
    # Choose the least vertex, its two opposite-side neighbors, then
    # their common neighbor. The two within-side edges only need color.
    ys = [set(combinations(sorted(k[0]), 2)) for k in keys]
    zs = [k[1] for k in keys]
    adj = defaultdict(int)
    shape = {}
    for i, ng in graph.items():
        for j in ids(ng & ((1 << i) - 1)):
            u = ys[i] & ys[j]
            if not u or 4 * len(u) ** 2 < len(ys[i]) * len(ys[j]):
                continue
            t = zs[i] & zs[j]
            if not t or 4 * len(t) ** 2 < len(zs[i]) * len(zs[j]):
                continue
            adj[i] |= 1 << j
            adj[j] |= 1 << i
            shape[j, i] = u, t
    total = area = both = neither = 0
    around = defaultdict(list)
    cover = defaultdict(lambda: defaultdict(set))
    best = defaultdict(int)
    for i, mask in adj.items():
        larger = mask & (-2 << i)
        for j in ids(larger):
            for k in ids(larger & graph[j] & ((1 << j) - 1)):
                yr = shape[i, j][0] & ys[k]
                zr = shape[i, j][1] & zs[k]
                if not yr or not zr:
                    continue
                for x in ids(adj[j] & adj[k] & graph[i] & (-2 << i)):
                    y = yr & ys[x]
                    z = zr & zs[x]
                    sz = len(y) * len(z)
                    if not sz:
                        continue
                    total += 1
                    area += 4 * sz
                    score = int((k, j) in shape) + int((i, x) in shape)
                    both += score == 2
                    neither += score == 0
                    grid = (
                        (i, j),
                        (i, k),
                        tuple(sorted((x, j))),
                        tuple(sorted((x, k))),
                    )
                    for pos, e in enumerate(grid):
                        # The edge across from e is at position 3-pos.
                        around[e].append((grid, pos))
                        for b in y:
                            cover[e][b].update(z)
                        best[e] = max(best[e], sz)
    full = one = union = 0
    for e, view in cover.items():
        size = sum(len(z) for z in view.values())
        allowed = prod(map(len, shape[e]))
        assert best[e] <= size <= allowed
        union += 4 * size
        full += size == allowed
        one += best[e] == allowed
    assert both % 3 == 0
    # In-place removals in decreasing degree order, using the opposite
    # cross-edge to recover common placements for each surviving split.
    live = {
        e
        for e, t in cover.items()
        if 2 * sum(map(len, t.values())) >= prod(map(len, shape[e]))
    }
    half_once = len(live)
    while True:
        start = len(live)
        faces = hits = 0
        for e in sorted(live, key=lambda p: -len(around[p])):
            u, t = shape[e]
            seen = defaultdict(set)
            n = 0
            for grid, pos in around[e]:
                if live.issuperset(grid):
                    n += 1
                    v, w = shape[grid[3 - pos]]
                    common = t & w
                    for b in u & v:
                        seen[b].update(common)
            retained = sum(map(len, seen.values()))
            if 2 * retained < len(u) * len(t):
                live.remove(e)
            else:
                faces += 4 * retained
                hits += n
        if len(live) == start:
            assert hits % 4 == 0
            break
    return (
        len(shape),
        total,
        both,
        neither,
        area,
        len(cover),
        full,
        one,
        union,
        4 * sum(best.values()),
        half_once,
        len(live),
        faces,
        hits // 4,
    )


def grid_density():
    # The two convexity steps for labeled K_{s,t} with repetitions.
    for bits in range(512):
        rows = [(bits >> (3 * i)) & 7 for i in range(3)]
        for left, right in ((2, 2), (2, 3), (3, 2)):
            walks = 0
            for choices in product(rows, repeat=left):
                common = 7
                for x in choices:
                    common &= x
                walks += common.bit_count() ** right
            assert walks * 9 ** (left * right) >= bits.bit_count() ** (
                left * right
            ) * 3 ** (left + right)
    print("Checked the bipartite density bound on all 512 three-by-three graphs.")


def cases():
    grids = iter(read("key_grids"))
    table = iter(read("key_lists"))
    num = 0
    for h, tests in [
        (1, [(6, 6, k) for k in (320, 440, 560, 720)] + [(6, 8, 320), (8, 8, 320)]),
        (2, [(6, 6, k) for k in (240, 320, 440)]),
    ]:
        raw = raw_tables(h)
        for a, b, k in tests:
            keys = list(literal_keys(raw, a, b, k))
            pairs = equalities(keys, 3)
            for height in (1, 2, 3):
                records = defaultdict(lambda: [0] * 11)
                for j, graph in palette(keys, pairs, height):
                    if j > 2 or (j and len(graph) < 2):
                        continue
                    if height == 1 and j == 0:
                        assert next(grids) == (
                            h,
                            a,
                            b,
                            k,
                            1,
                            0,
                            2,
                            *grid_counts(keys, graph),
                        )
                    for d in (1, 2, 4):
                        t = triangle_counts(keys, graph, d)
                        for i, v in enumerate(t):
                            records[j, d][i] += v
                for j, d in product(range(3), (1, 2, 4)):
                    target = (h, a, b, k, height, j, d, *records[j, d])
                    actual = next(table)
                    assert target == actual, (target, actual)
                    num += 1
    assert next(table, None) is None and num == 243
    assert next(grids, None) is None
    print("Verified", num, "triangle rows and nine grid rows by integer division.")


if __name__ == "__main__":
    rates()
    projections()
    deletion_checks()
    grid_density()
    cases()
