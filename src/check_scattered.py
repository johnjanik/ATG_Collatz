"""Directed numerical checks for scattered bins and the long middle product."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations

from check_compatible import rates
from check_increments import read
from check_shared import DL, DU, PL, PU, SIG, kl, logs
from compatible_kernel import OPTIONS
from compatible_middle import constant
from scattered_bins import CASES, groups, minimum, moves, paths, rows
from scattered_pairs import CASES as PAIRS
from scattered_pairs import row
from shared_digits import parity


def rates_scatter():
    alpha = logs(3)[1]
    ceiling = F(".933509")
    assert SIG * alpha - 1 < F(".00805")
    assert 9 * ceiling * F(".062083") < F(".522")
    assert 9 * F("1.0161") < F("9.145")
    assert F("9.145") * ceiling * F(".062083") < F(".531")
    assert PU * logs(SIG / (1 - SIG))[1] < F(".51")
    entropy = 9 * (DL - F(".51") * F(".0161"))
    assert entropy > F("8.475") and 9 * DL > F("8.5495")
    for load, width, scatter, cut, common in [
        ("8.475", "9.145", ".32", "1.30", ".415"),
        ("8.5495", "9", ".54", "1.50", ".4455"),
    ]:
        w, L, r, b, power = map(F, (width, load, scatter, cut, common))
        assert L + 1 - w > r and L + 1 - r > 9
        assert L + 2 - b > w
        assert 9 * (L + 1 - b) - 8 * w == power
    assert F(".0001298") * (9 - F("1.30")) < F(".001")
    assert F(".0001333") * (9 - F("1.50")) < F(".001")
    print("Block cost and minimum-weight cost exceed", float(entropy), float(9 * DL))


def fixed_tail():
    # The total loss of a profile in the stated range is at most .001m.
    s = F(".00025")
    assert 8 * s - F(".001") == F(".001") and 4 * s == F(".001")
    assert F(".039") - F(".00805") > F(".03")
    # ln(2) < .694 is verified below in long_product.
    assert 2 * (PL * F(".03")) ** 2 / F(".694") > F(".001")
    assert F(".945") - F(".062083") / 3 - F(".039") > F(".885")
    assert F(".885") * F(".115") < F(".102")
    assert F(".018") - F(".00805") > F(".0099")
    assert 2 * (F(".0099") * PL) ** 2 / (F(".694") * F(".102")) > F(".001")
    assert F(".945") - F(".062083") / 3 - F(".018") > F(".906")
    max_length = F("9.1") * s
    assert F(".02") * (F(".906") - max_length) > F(".018")
    assert 5 * (DL - F(".51") * F(".02")) > F("4.695")
    assert 5 * F("1.02") == F("5.100")
    margin = 1 + F("4.695") - F("5.100")
    assert margin == F(".595") > F(".59")
    assert F(".126") * (F(1, 15) - max_length) > F(".00805")
    assert DL - F(".51") * F(".126") > F(".885")
    assert F(".885") > 2 * F(".44") and F(".44") * F("9.1") > 4
    for tail, width, gain in [(".885", "1.126", ".069"), (".949", "1", "1.79")]:
        cost = F("1.02") + F(width) - F(".939") - F(tail)
        assert 3 - F("9.1") * cost > F(gain)
    assert 9 * (F("1.888") - F(".06")) - 8 * F("2.02") == F(".292")
    assert (9 - F("1.02")) * F(".0001253") < F(".001")
    s = F(".00013")
    assert 8 * s > F(".001") > (8 - margin) * s
    assert 9 * s < (1 - DU) / 3
    assert DL - F(".5") > F(".44") > (4 * 9 + 2) * s
    print("Fixed-tail margin and clustered comparison", float(margin), float(8 * s))


def long_product():
    # Recheck the archived order-nine autocorrelation input.
    opt = OPTIONS[0]
    assert opt == (9, 63150, 20, 165, 6, 64, 21)
    table = [x for x in read("compatible_kernel") if x[0] == 9]
    b, eta, rate = rates(opt, table)[87]
    assert b < (eta - 1) * eta**86 and rate < F(".00172186")
    gamma = F(".00019334")
    assert 2 * kl(PL, F(".6315")) + F(".00172186") / 9 < gamma
    assert gamma * 9 * (1 - DL) < F(".000088")
    assert (9 + F(4, 3)) * F(".062083") < F(".65")
    n = DU - F(".790")
    assert 3 * (1 - DL) < DL - F(".790") and n < 4 * (1 - DU)
    gap = (1 - DU) * (DL - F(".947")) - gamma * n
    assert gap > F(".00011698") > 2 * F(".000058")
    delta = F(".000325")
    # ln 2 is below .694 by the first six terms of exp(.694).
    r = F(".694")
    assert 1 + r + r**2 / 2 + r**3 / 6 + r**4 / 24 + r**5 / 120 > 2
    unusual = 8 * PL**2 * delta**2 / (n * r)
    typical = (gap - 3 * delta / 9) / 2
    assert unusual > F(".000003") and typical > F(".000004")
    bad = F(".000008")
    assert bad * logs(1 + n / bad)[1] < F(".000115")
    print("Long product margins", *map(float, (gap, unusual, typical)))


def check_sample():
    table = list(read("scattered_bins"))
    assert table == [record for c in CASES for record in rows(*c)]
    for m, k in {(m, k) for m, k, *_ in CASES}:
        for w, c in paths(m, k):
            x = (-c * pow(3**k, -1, 1 << m)) % (1 << m)
            assert parity(x, m) == w
    for m, k, h in [(19, 12, 18), (22, 14, 20)]:
        a = k**k * (m - k) ** (m - k)
        assert a * (1 << h) <= m**m < a * (2 << h)
    audit = list(read("scattered_pairs"))
    assert audit == [row(*c) for c in PAIRS]
    print(
        "Incidence rows, pair rows, tested block transitions",
        len(table),
        len(audit),
        sum(x[-2] for x in audit),
    )


def example():
    J, j, r, G, R, cls = groups(22, 14, 10)
    assert (J, j, r, G, R) == (12, 8, 2, 6561, 729)
    w = cls[5, 0]
    C = moves(w, 9, 5, 22, 14, 10, G, R, True)
    assert C[464, -12, 194] == max(C.values()) == 12
    used = []
    for x, y in w.items():
        if y // G == 464 and x % 32 == 27:
            t = w[x - 4]
            assert t // G == 194 and t % G == y % G
            used.append(y % G)
    assert len(set(used)) == 12 and 2663 in used
    assert constant(23) - constant(27) == -12
    assert 464 % 9 == 194 % 9
    print("Common prefix move", sorted(used))


def rectangles():
    """Check four distinct bins in the actual product used in the figure."""
    _, _, _, G, R, cls = groups(22, 14, 10)
    words = cls[5, 0]
    bins = Counter(y // G for y in words.values())
    heads = {x % 32 for x in words}
    tails = {x >> 5 for x in words}
    by_fixed = defaultdict(set)
    for t in tails:
        by_fixed[t % 1024, minimum(t >> 10, 7)].add(t)
    assert len({minimum(p, 5) for p in heads}) == 1
    moves_by_start = Counter()
    D = G * R
    unit = pow(1 << 17, -1, D)
    for p, q in permutations(heads, 2):
        for part in by_fixed.values():
            for t, u in permutations(part, 2):
                vals = tuple(words[x + 32 * y] for y in (t, u) for x in (p, q))
                labels = tuple(y // G for y in vals)
                if len(set(labels)) != 4 or min(bins[z] for z in labels) < 9:
                    continue
                a, b, c, d = labels
                assert (a + d - b - c) % R == 0
                assert vals[0] % G == vals[1] % G
                assert vals[2] % G == vals[3] % G
                step = unit * (constant(u >> 10) - constant(t >> 10)) % D
                assert (vals[2] - vals[0]) % D == (vals[3] - vals[1]) % D == step
                moves_by_start[labels] += 1
    sample = tuple(
        divmod(words[p + 32 * t], G) for t in (30421, 46805) for p in (27, 23)
    )
    assert sample == ((464, 2663), (194, 2663), (492, 535), (222, 535))
    label = tuple(b for b, _ in sample)
    assert (sum(moves_by_start.values()), len(moves_by_start)) == (106440, 88872)
    assert moves_by_start[label] == 4
    print(
        "Rectangles, distinct bin tuples, example multiplicity",
        sum(moves_by_start.values()),
        len(moves_by_start),
        moves_by_start[label],
    )


def independent_moves():
    # Independent ordered-pair audit, with no grouping by the outside bits.
    # Count matching coordinates and inspect the exact retained jump.
    for m, k, h, cutoff in CASES:
        if m > 19 or h == 18:
            continue
        _, _, _, G, R, cls = groups(m, k, h)
        for (a, _), words in cls.items():
            bins = Counter(y // G for y in words.values())
            heavy = [(w, y // G) for w, y in words.items() if bins[y // G] >= cutoff]
            for prefix in [0, 1]:
                i, n = (0, a) if prefix else (m - 7, 7)
                mask = (1 << n) - 1
                exact = Counter()
                for w, z in heavy:
                    for other, t in heavy:
                        if z == t or (w ^ other) & ~(mask << i):
                            continue
                        x, y = (w >> i) & mask, (other >> i) & mask
                        if minimum(x, n) == minimum(y, n):
                            exact[z, constant(y) - constant(x), t] += 1
                assert moves(words, cutoff, a, m, k, h, G, R, prefix) == exact


if __name__ == "__main__":
    rates_scatter()
    fixed_tail()
    long_product()
    check_sample()
    example()
    rectangles()
    independent_moves()
