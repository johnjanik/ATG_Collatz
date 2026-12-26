"""Exact arithmetic and finite certificates for the window projection bounds."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial
from pathlib import Path

from check_increments import read
from check_renewal_intervals import moment
from check_shared import DL, DU, PL, PU, logs
from compatible_middle import constant
from renewal_core import local_vectors, terminal_interval
from scattered_bins import paths
from translation_stats import code
from window_fibers import CAP, INV, PROFILE, D, G, K, M, R, table


def rates():
    mu = 8 * F(".00012515") - F(".001")
    beta = F(".00000121")
    assert mu == F(".0000012") < beta
    a = F(".00104")
    loge = logs(sum(F(1, factorial(i)) for i in range(12)))[0]
    assert 2 * PL**2 * a * a * loge > F(".000001242") > beta
    s = F("1.030818616")
    assert moment(6) < s
    kappa = F(".44206")
    assert (64 * PU / 4) * logs(s)[1] < kappa
    c = F(".4881")
    assert PU * logs(PU / (1 - PU))[1] < c
    assert 9 * PL * logs(PL / (1 - PL))[0] > 1
    r = 9 * DL - 8
    assert r - kappa > F(".1075")
    assert a * (8 + 9 * c + kappa) < F(".01335")
    assert 2 * r - kappa > F(".657")
    assert a * (16 + 18 * c + kappa) < F(".0263")
    err = 64 * beta
    assert err == F(".00007744")

    # Bound f(x) from below by squaring with a positive left side.
    def above(x, y, b=F(".1075"), q=F(".01335"), extra=err):
        z = b * x - y - extra
        assert z > 0 and z * z > q * q * x

    above(F(".018"), F(".000066"))
    assert 9 * mu + F(".000055") < F(".000066")
    assert 2 * F(".1075") ** 2 * F(".018") > F(".01335") ** 2
    L = F(".00004")
    assert 23700 * L == F(".948") < DL - F(".00052")
    unit = F(".0000027")
    joint = F(".0000231")
    above(3000 * L, 3000 * unit)
    above(3000 * L, 3000 * joint, F(".657"), F(".0263"))
    # Same disjoint windows for the joint-pair and the two digit tests.
    defect = min(F(".1075") * L - unit, (F(".657") * L - joint) / 2)
    assert defect == F(".00000159")
    assert (3300 * defect - 3 * err / 2) ** 2 > F(".01335") ** 2 * 3300 * L
    assert 3300 * defect > 3 * err / 2
    slack = F(".00000005")
    goal = F(".0000014")
    assert joint - 18 * mu - slack > goal
    assert 10 * (unit - F(".00000145")) > 9 * mu + slack
    assert 23700 - 3300 - 2 * 10 > 20000
    # Windows allowing resampling with the complete shared record fixed.
    above(1400 * F(".00016"), 1400 * (9 * mu + slack + goal))
    assert 5900 * F(".00016") == F(".944")
    assert 4500 * goal == F(".0063")
    assert 20000 * goal == F(".028")
    assert 216 * (unit - goal - mu - slack) == 9 * mu
    assert 23700 - 3300 - 2 * 10 - 216 > 20000
    assert 20000 * F(".0000026") - mu - slack == F(".05199875")
    slope = F("3.835")
    assert 9 * c + kappa - 1 < slope
    for count, bound in [(20000, F(".0802")), (23700, F(".0968"))]:
        x = count * L
        variance = F(81, 4) + slope * (9 + slope) * (1 - x)
        remaining = F(".1075") * x - err - 9 * mu - slack - bound
        assert remaining > 0 and remaining**2 > a**2 * variance
    assert r - 8 * F(".00052") - F(".4417") > F(".103739")
    assert r + F(".001") - F(".44586") < F(".104741")
    assert 9 * DU - 8 + F(".001") - F(".44586") < F(".104741")
    assert PL / 4 > F(".1577")
    print("Profile, renewal, mixed digit and common-window margins verified.")


def scan_check():
    rows = list(read("window_fibers"))
    assert [r[0] for r in rows] == list(range(1, 16))
    # Independent enumeration from 5-bit pieces and their concatenation.
    wts = [4, 4, 3, 2]
    blocks = [[x for x in range(32) if x.bit_count() == v] for v in wts]
    bins = defaultdict(list)
    for pieces in product(*blocks):
        w = sum(x << (5 * i) for i, x in enumerate(pieces))
        if all(3 ** (w % (1 << t)).bit_count() >= 1 << t for t in range(1, M + 1)):
            z = (constant(w) * INV % D) // G
            bins[z].append(w)
    assert table() == {z: sorted(ws)[:CAP] for z, ws in bins.items()}
    assert (M, K, PROFILE, R) == (20, 13, (4, 8, 11, 13), 81)
    labels = table()
    # Compute the number of distinct nine-keys by hashing the actual
    # link history and the exterior of the anchor. Given these, all
    # other exteriors are forced, by local injectivity.
    groups = defaultdict(list)
    for row in labels.values():
        pieces = {x: tuple(constant(x >> (5 * i) & 31) for i in range(4)) for x in row}
        for w in row:
            vectors = sorted(
                tuple(a - b for a, b in zip(pieces[y], pieces[w]))
                for y in row
                if y != w
            )
            for choice in combinations(vectors, 8):
                groups[choice].append(w)
    for mask, words, n, keys, pairs, peak, partners, images, near, wrap, load in rows:
        bits = sum(31 << (5 * i) for i in range(4) if mask >> i & 1)
        dist = Counter()
        for wset in groups.values():
            dist.update(Counter(w & ~bits for w in wset).values())
        assert words == sum(map(len, labels.values()))
        assert n == sum(v * c for v, c in dist.items())
        assert keys == sum(dist.values()) and peak == max(dist)
        assert pairs == sum(v * (v - 1) * c for v, c in dist.items())
        assert images >= partners > 0 and 3 * CAP >= load > 0
        assert images >= near >= wrap >= 0
    assert rows[-1][4] > 0 and rows[-1][-2] > 0
    print("All 15 masks agree with independent whole histories.")


def projection_checks():
    # A non-Cartesian family. At each slot, each block has a symbol
    # in {0,1,2}. Couple the two ends by their shared label list.
    rows = [x for x in product(range(3), repeat=4) if sum(x) % 3 != 0]
    labels = {x: tuple(v == 2 for v in x) for x in rows}
    pairs = [(x, y) for x in rows for y in rows if labels[x] == labels[y]]
    strict = False
    for mask in range(1, 16):
        I = [i for i in range(4) if mask >> i & 1]

        def ext(x, I=I):
            return tuple(v for i, v in enumerate(x) if i not in I)

        # Group within each outside label even when exteriors differ.
        for b in {ext(labels[x]) for x in rows}:
            active = [x for x in rows if ext(labels[x]) == b]
            degrees = Counter(ext(x) for x in active)
            cells = Counter(labels[x] for x in active)
            matrix = Counter((ext(x), ext(y)) for x, y in pairs if ext(labels[x]) == b)
            assert sum(matrix.values()) == sum(n * n for n in cells.values())
            assert len(active) ** 2 <= len(cells) * sum(matrix.values())
            for e, f in product(degrees, repeat=2):
                strict |= matrix[e, f] < degrees[e] * degrees[f]
            assert sum(degrees[e] * degrees[f] for e, f in matrix) <= len(active) ** 2
        # Product of the successive conditional probabilities on a mask
        # sums to at most one with all other letters fixed.
        for order in [(0, 1, 2, 3), (3, 2, 1, 0), (1, 3, 0, 2)]:
            sums = Counter()
            for x in rows:
                live = rows
                wt = F(1)
                for j in order:
                    nxt = [y for y in live if x[j] == y[j]]
                    if j in I:
                        wt *= F(len(nxt), len(live))
                    live = nxt
                sums[ext(x)] += wt
            assert max(sums.values()) <= 1
    assert strict
    print("Coupled exterior, collision and sequential probability checks passed.")


def mixed_readings():
    """Read actual integer shifts in both directions under the selected law.

    Use one-slot destinations at the reduced depth, before history filtering.
    Charge the exact local multiplicity in place of its asymptotic bound.
    """
    words = sorted(w for row in table().values() for w in row)
    links = [constant(w) for w in words]
    pieces = [tuple((w >> (5 * i)) & 31 for i in range(4)) for w in words]
    ternary = [3 ** (K - a) for a in (0,) + PROFILE]
    collision = False
    checks = 0
    for source in (min(links), max(links)):
        shifts = [link - source for link in links]
        digits = {}
        for i in range(4):
            digits[i, 0] = [(t >> (5 * i)) & 31 for t in shifts]
            digits[i, 1] = [
                (t // ternary[i + 1]) % (ternary[i] // ternary[i + 1]) for t in shifts
            ]
        for sides in product((-1, 0, 1), repeat=4):
            # -1 is exterior, 0 reads the leftmost remaining piece and
            # 1 reads the rightmost. This runs over each end order once.
            avail = [i for i in range(4) if sides[i] >= 0]
            paths = [tuple(x[i] for i in range(4) if sides[i] < 0) for x in pieces]
            population = Counter(paths)
            mass = [F(population[path], len(words)) for path in paths]
            for side in sides:
                if side < 0:
                    continue
                i = avail.pop(-1 if side else 0)
                digit = digits[i, side]
                # A revealed piece and the earlier pieces determine the
                # digit even for negative shifts, with all carries included.
                seen = {}
                outcomes = defaultdict(set)
                for key, x, d_i in zip(paths, pieces, digit):
                    assert seen.setdefault((key, x[i]), d_i) == d_i
                    outcomes[key, d_i].add(x[i])
                peak = max(map(len, outcomes.values()))
                assert side or peak == 1
                collision |= peak > 1
                occurrences = Counter(zip(paths, digit))
                population = Counter(paths)
                for j, (key, x, d_i) in enumerate(zip(paths, pieces, digit)):
                    mass[j] *= F(occurrences[key, d_i], population[key] * peak)
                    paths[j] += (x[i],)
            assert len(set(paths)) == len(words)
            assert sum(mass) <= 1
            checks += 1
    assert collision and checks == 162
    print("Verified both signs and ternary multiplicities in", checks, "end orders.")


def terminal_cascade():
    """Check the diagram from integer links, then test all exterior classes."""
    m, k, h = 37, 24, 4
    d = 3**k
    inv = pow(1 << (m + h), -1, d)
    g = 3**22
    assert g <= 2 * ((d + k * d // (3 << m)) >> h) + 1 < 3 * g

    def minimum(w, n):
        # Compare 3^weight / 2^t over all positions with one denominator.
        return min(
            range(n + 1),
            key=lambda t: 3 ** (w % (1 << t)).bit_count() << (n - t),
        )

    first = (2779, 1723, 2683, 2743, 2295, 2287, 2463, 863, 1343)
    links = dict(paths(12, 8))
    diff = tuple(links[w] - links[first[0]] for w in first[1:])
    assert local_vectors(links, diff) == [first]
    assert all(minimum(w, 12) == 0 for w in first)
    lift = tuple(t * 3**16 for t in diff)
    lo, hi = terminal_interval(lift, inv, d, g)
    assert (lo, hi) == (23331322782, 24407490806)

    def options(n, at):
        return [
            w
            for w in range(1 << (n - 1), 1 << n)
            if w.bit_count() == 8 and w % 16 == 15 and minimum(w, n) == at
        ]

    rows = options(12, 0)
    cols = options(13, 12)
    assert (len(rows), len(cols)) == (16, 30)
    live = set()
    for (i, a), (j, b) in product(enumerate(rows, 1), enumerate(cols, 1)):
        words = [w + (a << 12) + (b << 24) for w in first]
        assert all(minimum(w, m) == 0 for w in words)
        cs = [constant(w) for w in words]
        assert tuple(c - cs[0] for c in cs[1:]) == lift
        shared = len({(inv * c % d) // g for c in cs}) == 1
        assert shared == (lo <= inv * cs[0] % g <= hi)
        if shared:
            live.add((1, i, j))  # One forced first piece.
    tex = (Path(__file__).resolve().parents[1] / "note/window-fibers.tex").read_text()
    for label, count in zip(("goneA", "goneB", "goneC", "kept"), (31, 19, 15, 14)):
        assert len(live) == count
        after = live.copy()
        for mask in range(8):

            def exterior(v, mask=mask):
                return tuple(x for j, x in enumerate(v) if not (mask >> j & 1))

            sizes = Counter(map(exterior, live))
            bound = 1 << (mask >> 1).bit_count()
            after.difference_update(v for v in live if sizes[exterior(v)] < bound)
        assert (after == live) == (label == "kept")
        plotted = live if label == "kept" else live - after
        data = tex.split(r"\def" + "\\" + label + "{", 1)[1].split("}", 1)[0]
        assert data == ",".join(f"{i}/{j}" for _, i, j in sorted(plotted))
        live = after
    print("480 actual nines, terminal classes and all diagram entries verified.")


def example():
    # Prefix choices of weight 8 ending at a fixed eighth odd position.
    prefixes = [987, 955, 891, 763, 983, 951, 887, 759, 975]
    assert set(prefixes) <= {w for w, c in paths(10, 8) if w >> 9}
    assert len({constant(w) % 3**8 for w in prefixes}) == 9
    n = 9
    m = (3 ** (4 * n)).bit_length() - 1
    end = [(3 ** (4 * i)).bit_length() - 3 for i in range(2, n + 1)]
    assert end[0] == 10 and end[-1] == m - 2
    weights = [12 * 2 ** end[i] * 3 ** (4 * (n - i - 3)) for i in range(n - 2)]
    records = set()
    anchors = []
    for choices in product((0, 1), repeat=n - 2):
        w = prefixes[0]
        for b, lo, hi in zip(choices, end, end[1:]):
            w |= (3 + (1 << (2 + b)) + (1 << (hi - lo - 1))) << lo
        assert w.bit_count() == 4 * n
        assert all(3 ** (w % (1 << t)).bit_count() >= 1 << t for t in range(m + 1))
        records.add(code(w, m, 4))
        c = constant(w)
        for pref in prefixes:
            assert constant((w & ~1023) | pref) - c == 3 ** (4 * n - 8) * (
                constant(pref) - constant(prefixes[0])
            )
        anchors.append(c)
    assert len(records) == 1
    counts = Counter(y - x for x in anchors for y in anchors)
    for signs in product((-1, 0, 1), repeat=n - 2):
        t = sum(a * b for a, b in zip(signs, weights))
        assert counts[t] == 2 ** signs.count(0)
    assert len(counts) == 3 ** (n - 2)
    print(
        "Nine-slot control example verified on",
        len(anchors),
        "anchors and",
        len(counts),
        "shifts.",
    )


if __name__ == "__main__":
    rates()
    scan_check()
    projection_checks()
    mixed_readings()
    terminal_cascade()
    example()
