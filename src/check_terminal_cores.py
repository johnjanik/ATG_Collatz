"""Independent arithmetic checks for the aggregate terminal counts and rates."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from check_carries import fourth_root_upper
from check_compatible import rates
from check_increments import read
from check_shared import DU, PL, PU, SIG, entropy, kl, logs
from compatible_middle import constant
from completion_rank import OPTION
from terminal_cores import INV, D, G, H, K, M, pieces, stable, tables


def rectangle_sizes(table):
    """Independently try every nonempty subset of rows."""
    rows = [0] * 16
    for i, j in table:
        rows[i] |= 1 << j
    common = [(1 << 30) - 1]
    result = set()
    for mask in range(1, 1 << 16):
        bit = mask & -mask
        cols = common[mask - bit] & rows[bit.bit_length() - 1]
        common.append(cols)
        if cols:
            result.add((mask.bit_count(), cols.bit_count()))
    return result


def aggregate():
    expected = list(read("terminal_cores"))
    assert [(r[0], r[1]) for r in expected] == list(product(range(5), repeat=2))
    assert (M, K, H, D // G) == (37, 24, 4, 9)
    # Scan circular arcs of first labels, with a unique leftmost prefix
    # for every group of nine in a common arc of width G.
    prefixes = sorted(
        constant(w)
        for w in range(1 << 12)
        if w.bit_count() == 8
        and all(3 ** (w % (1 << i)).bit_count() >= 1 << i for i in range(1, 13))
    )
    labels = [c * 3**16 * INV % D for c in prefixes]
    assert len(set(labels)) == 85
    shifts = [
        ((i, j), INV * ((constant(a) * 3**8 << 12) + (constant(b) << 24)) % G)
        for i, a in enumerate(pieces(12))
        for j, b in enumerate(pieces(13))
    ]
    cells = tables()
    example = (1151, 503, 943, 2399, 763, 1711, 2679, 1499, 2767)
    key = tuple(prefixes.index(constant(x)) for x in example)
    example_table, example_width = cells[key]
    assert example_width == 16960408074 and len(example_table) == 270
    live = stable(example_table, (4, 16))
    assert len(live) == 240
    assert min(Counter(i for i, _ in live).values()) == 16
    assert min(Counter(j for _, j in live).values()) == 6
    kinds = Counter()
    for first, y in enumerate(labels):
        later = [i for i, z in enumerate(labels) if 0 < (z - y) % D < G]
        for rest in combinations(later, 8):
            width = G - max((labels[i] - y) % D for i in rest)
            box = frozenset(ij for ij, step in shifts if (y + step) % G < width)
            if box:
                assert cells.pop(tuple(sorted((first, *rest)))) == (box, width)
                kinds[box, width] += 1
    assert not cells
    assert sum(kinds.values()) == 10064
    rectangles = {box: rectangle_sizes(box) for box in {box for box, _ in kinds}}
    assert len(rectangles) == 204
    assert max(v for u, v in rectangles[example_table] if u >= 4) == 15

    # Check the sums using one deletion at a time. The simultaneous first
    # pass and the number of rounds are checked by a separate set iteration.
    for (
        a,
        b,
        tested,
        n0,
        n1,
        n2,
        rounds,
        raw,
        start,
        final,
        s0,
        s1,
        s2,
        peak,
        share,
        *extras,
    ) in expected:
        total = [0] * 9
        max_round = best = 0
        diagnostics = [0] * 6
        for (box, width), weight in kinds.items():
            current = box
            sizes = [len(box)]
            while current:
                rows = Counter(u for u, v in current)
                cols = Counter(v for u, v in current)
                nex = frozenset(
                    (u, v)
                    for u, v in current
                    if (len(current) >> (a + b)) and rows[u] >> b and cols[v] >> a
                )
                if current == nex:
                    break
                current = nex
                sizes.append(len(nex))
            left = set(box)
            while left:
                if len(left) < 1 << (a + b):
                    left.clear()
                    break
                rows = Counter(u for u, v in left)
                cols = Counter(v for u, v in left)
                victim = next(
                    ((u, v) for u, v in left if rows[u] < 1 << b or cols[v] < 1 << a),
                    None,
                )
                if victim is None:
                    break
                left.remove(victim)
            assert left == current
            area = max(
                (u * v for u, v in rectangles[box] if u >= 2**a and v >= 2**b),
                default=0,
            )
            for i, n in enumerate(
                [
                    len(left) if width > G // 4 else 0,
                    len(left) if width > G // 2 else 0,
                    area,
                ]
            ):
                if n:
                    diagnostics[2 * i] += weight * 9
                    diagnostics[2 * i + 1] += weight * 9 * n**2
            max_round = max(max_round, len(sizes) - 1)
            best = max(best, len(left))
            for j, n in enumerate([sizes[0], sizes[min(1, len(sizes) - 1)], len(left)]):
                for z, cost in enumerate([int(n > 0), n, n * n]):
                    total[3 * z + j] += 9 * weight * cost
        assert diagnostics == extras
        assert total == [n0, n1, n2, raw, start, final, s0, s1, s2]
        assert n0 == tested == 90576 and max_round == rounds and best == peak
        assert share == (10**6 * peak**2 // s2 if s2 else 0)
    print(
        "Checked all 90,576 ordered-anchor cells and 25 aggregate rows.",
        len(rectangles),
        "terminal tables.",
    )


def exhaustive():
    # On tiny sets compute the best witness containing each point directly.
    cube = list(product(range(2), repeat=3))
    for scores in ((1, 2, 2), (F(3, 2), 2, F(5, 4))):
        for discount in (F(1), F(2)):
            witnesses = []
            for bits in range(256):
                table = {v for j, v in enumerate(cube) if bits >> j & 1}
                if all(
                    sum(
                        all(v[i] == w[i] for i in range(3) if not mask >> i & 1)
                        for w in table
                    )
                    * discount
                    >= prod(scores[i] for i in range(3) if mask >> i & 1)
                    for v in table
                    for mask in range(8)
                ):
                    witnesses.append(table)
                target = set().union(*(t for t in witnesses if t <= table))
                assert stable(table, scores, discount) == target
    print("Checked every subset of the three-bit cube against all possible witnesses.")


def cutoffs():
    p7 = F(".00021183")
    assert rates((7, 63080, 20, 87, 6, 64, 21), list(read("anchor_moment")))[87][2] < p7
    xi = F(".00000011")
    assert 2 * kl(PU, F(".6308")) < xi
    cap, goal = F(".00012515"), F(".001")
    gain = 7 * (goal - 7 * cap - xi) - p7
    assert gain == F(".00065505")
    gamma = (1 - DU) / DU
    assert 8 * gamma * gain > F(".00027606")
    assert 6 * gamma < 1 and 8 * gamma * gain / (1 - 6 * gamma) > F(".00040365")
    assert (1 + DU) * F(".00102566") < 2 * goal
    # A pair-sum cutoff on capped subfamilies, with recomputed populations.
    inc = 8 * gamma * gain / (2 + 56 * gamma)
    assert inc > F(".000055")
    print(
        "New normalized history deficit, capped square margin",
        float(8 * gamma * gain),
        float(inc),
    )


def price():
    # Use the archived integer bounds. check_links verifies the orbit input,
    # rounding allowance, and the binary fourth sums.
    value = list(read("link_ternary"))[-1][-1]
    assert value == 331809851345108431085018990726954
    upper = (fourth_root_upper(F(value, 2**118)) + 501 * F(2, 10**11)) ** 4
    eta = F("1.000977275668")
    c3 = F(".001409223")
    assert upper < (eta - 1) * eta**22 and logs(eta)[1] < c3
    assert rates(OPTION, list(read("completion_rank")))[236][2] < F(".00452965")
    a, b, c, t = F(".63225"), F(".6157"), F(".6308"), F(1295, 2048)

    def odds(z, i=1):
        return logs(z / (1 - z))[i]

    def loss(z):
        return max(kl(PL, z), kl(PU, z))

    def beta(z):
        assert c3 + 4 * (odds(z) - odds(t, 0)) < 0
        assert PL * c3 - 4 * loss(z) > F(".000011")
        return PU * c3 + 4 * (loss(t) - min(kl(PL, z, 0), kl(PU, z, 0)))

    phi = (beta(c) + F(".000011")) / 2
    assert phi < F(".000462017") and beta(a) < F(".000891622")
    address = (4 * (DU + loss(c)) - 1 + (3 * beta(c) + F(".000011")) / 4) / 3
    assert address < F(".93350330")
    n = DU + loss(a) + (DU + loss(b) - 1) / 3 + (3 * beta(a) + F(".00000513")) / 12
    n -= (odds(a, 0) - odds(b)) * (SIG - PU)
    k = entropy(SIG, 0) + entropy(4 * PL - 3 * SIG, 0) / 3
    assert 4 * PL - 3 * SIG > F(1, 2)
    e = F(".00452965") + 36 * loss(F(".5975"))
    slope = 17 * (1 + phi) / 2 - e + 36 * loss(c)
    assert 64 * (F(17, 2) - e) * logs(3)[0] > 14 * (
        95 * (odds(a) - odds(b, 0)) + odds(SIG)
    )
    v = 1 + 18 * (2 * DU - 1) + e + slope * (logs(3)[1] * SIG - 1)
    g = (14 * (95 * n + k) + 64 * v) / 78
    assert n < F(".933223690") and k < F("1.266290") and v < F("17.39212711")
    assert g < F("30.4104066") and 3 * g / 2 < F("45.61561")
    print(
        "Fourth sum, row, rank and uniform price rates",
        *map(float, (logs(eta)[1], n, v, 3 * g / 2)),
    )


if __name__ == "__main__":
    cutoffs()
    price()
    exhaustive()
    aggregate()
