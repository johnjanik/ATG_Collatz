"""Whole-link, arithmetic and recurrence checks for joint_support.csv."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product

from check_increments import read
from check_rectangle_pairs import raw_tables
from check_shared import DL, DU, PL, PU, entropy, logs
from check_triple_forms import equalities, literal_keys, rank
from rectangle_pairs import TESTS


def rates():
    assert PL < 1 / logs(3)[1] < 1 / logs(3)[0] < PU
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    m = 10**6
    h = DL * m
    jmin, jmax = (1 - DU) * m, m - h
    dmax = 520
    w = 1276
    saving = 552
    rho = w - saving
    size = 9 * h - 8 * (m + dmax) - 441700 + w
    assert size > 105015
    # l_T <= J*d + a*e, where e is the height at the tail cut.
    a = -logs(1 - PU)[0]
    assert F("1.43803") < a < F("1.43804")
    cap = (
        8
        * (1 - DU)
        / DU
        * (7 * (w - 7 * F("125.15")) - F("150.22"))
        / (1 + 56 * (1 - DU) / DU)
    )
    assert cap > F("282.67")
    for j, u, old, tsave, de, df, fixed, pref in (
        (0, 0, 0, 0, 145050, 151880, 371309, 380282),
        (1, F(".23"), 33560, 1447, 95632, 100335, 421020, 429964),
        (2, F(".22"), 61620, 2643, 46173, 48839, 470479, 479378),
    ):
        ell = F("83.27") - F("21.25") * j
        s = 3 - j
        b = 2 * PU - 1
        log_m = logs(1 + j * b**3 * u + (j - 1) * b**2 * u**2)[1]
        cost = j * (PL * logs(1 + u)[0] + (1 - PL) * logs(1 - u)[0]) - log_m
        prefix = cost * jmin - j * j * (1 + logs(1 + u)[1])
        slope = log_m - j * logs(1 - u)[0] + j
        tail = prefix - slope * dmax
        assert cost >= 0 and tail >= tsave
        # Both rate expressions attain their worst value at e=dmax.
        assert s * a - 3 + slope > 0 and (9 + s) * a - 11 + slope > 0
        length = DU * jmax + a * dmax
        assert length < F("48287.83")
        early = 3 * j + s * length - ell + min(w - cap - rho, saving + F("10.8") - tail)
        full = (
            3 * j
            + s * jmax
            + 3 * dmax
            - ell
            + min(w - cap - rho, saving - (rho + ell - 3 * j + old) / 19)
        )
        same = h + rho + ell - 3 * j - (9 + s) * length + tail
        first = h + rho + ell - 3 * j - (9 + s) * DU * jmax + prefix
        assert early < de and full < df
        assert same > fixed and first > pref
        if j == 2:
            assert fixed - 441700 > 28778 and size - df > 56176
        if j == 1:
            assert size - df > 4680
        print(
            "Rank",
            j,
            "terminal saving, early loss, total loss, tail bins, prefix bins",
            *(round(float(x), 5) for x in (tail, early, full, same, first)),
        )


def common_signs():
    # Check the extremal moment directly under all predictable sign
    # choices on up to three additional triples. Eliminate the original
    # row only after averaging over all new independent input signs.
    for j, u in ((1, F(".207")), (2, F(".156"))):
        for k in (1, 2, 3):
            best = 0
            for flips in product((-1, 1), repeat=j * k):
                total = 0
                for base in product((-1, 1), repeat=j + 1):
                    v = 1
                    for x in base:
                        v *= 1 + u * x
                    for i in range(k):
                        a = 0
                        for x in (-1, 1):
                            part = 1 + u * x
                            for l in range(j):
                                part *= (
                                    1 + u * x * base[0] * base[l + 1] * flips[i * j + l]
                                )
                            a += part / 2
                        v *= a
                    total += v
                best = max(best, total / 2 ** (j + 1))
            assert best == joint_average(j, k, u)


def joint_average(j, k, u):
    r = 2**j - 1
    return ((1 + r * u * u) ** (k + 1) + r * (1 - u * u) ** (k + 1)) / (r + 1)


def multiple_rates():
    m = 10**6
    h = DL * m
    jmin = (1 - DU) * m
    jmax = m - h
    theta = 1 - DL
    a = -logs(1 - PU)[0]
    b = F("125.15")
    for j, k, drop, ut, up, tail_floor, front_floor in [
        (0, 3, 0, "0", "0", 81748, 95208),
        (0, 4, 1, "0", "0", None, 86),
        (1, 5, 0, ".207", ".215", 39579, 56952),
        (1, 8, 6, ".194", ".202", 41395, 60507),
        (2, 11, 0, ".156", ".16", 2862, 30813),
        (2, 17, 6, ".14", ".144", 5967, 40423),
    ]:
        words = 9 + 3 * k - drop
        free = 9 + (3 - j) * k - drop
        ell = F("83.27") - F("21.25") * j
        allowance = h + 724 + k * ell - 3 * j - drop * b

        def gain(tilt, j=j, k=k):
            if not j:
                return 0, 0
            u = F(tilt)
            cells = (j + 1) * (k + 1)
            inputs = j + k + 1
            la = logs(joint_average(j, k, u))[1]
            lp = logs(1 + u)[0]
            lm = logs(1 - u)[0]
            moment = cells * (PL * lp + (1 - PL) * lm) - la - inputs * theta
            assert moment > 0
            base = jmin * moment - j * cells * logs(1 + u)[1] - j * j * k
            slope = la - cells * lm - inputs * (a - 1) + j * k
            return base, slope

        base, slope = gain(ut)
        # Use a single upper enclosure for a in the full expression
        # (its net coefficient as a cost is free-inputs >= 0).
        assert free * a + slope > words - 1
        tail = allowance - free * (DU * jmax + 520 * a) + base - slope * 520
        front = allowance - free * DU * jmax + gain(up)[0]
        assert tail_floor is None or tail > tail_floor
        assert front > front_floor
        print("Rank and words", j, words, "tail and prefix", float(tail), float(front))


def small_boxes():
    # Enumerate the rectangle through each root rather than using a product
    # of two lengths. Keep one record for each relevant set of sizes.
    costs = {}
    for bits in range(128):
        levels = {i for i in range(7) if bits >> i & 1}
        costs[bits] = {(x, y, z) for x in (0, 1) for y, z in permutations(levels, 2)}
    for x, y in combinations(range(128), 2):
        assert costs[x] & costs[y] == costs[x & y]
    assert all(
        len(v) == 2 * k.bit_count() * (k.bit_count() - 1) for k, v in costs.items()
    )


def checked_counts(keys):
    hits = equalities(keys, 3)
    groups = Counter()
    # Independent generation by whole-word division uses sets of actual
    # terminal cells, not the bit masks in the data generator.
    keys = [(y, t, frozenset(l), frozenset(permutations(y, 2))) for y, t, l, _ in keys]
    for i, (y, t, l, front) in enumerate(keys):
        for k, (v, z, n, other) in enumerate(keys[i + 1 :], i + 1):
            if not l.isdisjoint(n) or t.isdisjoint(z):
                continue
            same = front & other
            if not same:
                continue
            colors = (0, 0, 0)
            if (i, k) in hits:
                colors = []
                for h in range(1, 4):
                    eq = [(a, b) for r, a, b, _ in hits[i, k] if r <= h]
                    colors.append(
                        -1 if any(a != b for a, b in eq) else rank([a for a, _ in eq])
                    )
                colors = tuple(colors)
            groups[
                colors,
                len(t & z),
                len(front),
                len(other),
                len(t),
                len(z),
                len(same),
                len(y & v),
            ] += 1
    ans = defaultdict(Counter)
    for (colors, j, a, b, t, z, c, r), mult in groups.items():
        # The two orientations of the first axis cancel in both fractions.
        f = 2 * c * j
        mass = F(c * j) ** 2 / (a * b * t * z)
        values = [
            1,
            j,
            2 * r * j,
            f,
            (a + b) * j,
            a * t + b * z,
            f * int(4 * c * c >= a * b),
        ]
        values.extend(f * int(k * k * mass >= 1) for k in (2, 4, 8))
        values.extend(
            (f * int(r >= 4), f * int(r == 7), int(16 * mass >= 1), int(r >= 4))
        )
        for h, color in enumerate(colors, 1):
            if color >= 0:
                for col, value in enumerate(values):
                    ans[h, color][col] += mult * value
    return ans


def cases():
    rows = iter(read("joint_support"))
    reference = iter(read("triple_forms"))
    checked = 0
    for h in (1, 2):
        raw = raw_tables(h)
        for a, b, n in TESTS:
            groups = checked_counts(list(literal_keys(raw, a, b, n)))
            for height in (1, 2, 3):
                record = next(reference)
                assert record[:5] == (h, a, b, n, height)
                expected = [record[5] - record[7], record[12] + record[13], record[14]]
                for r in range(3):
                    stats = tuple(groups[height, r][k] for k in range(14))
                    assert stats[3] == expected[r]
                    assert next(rows) == (h, a, b, n, height, r, *stats)
                    checked += 1
    assert next(rows, None) is None and next(reference, None) is None
    assert checked == 126
    print("Checked", checked, "rows by joint support and whole-link arithmetic.")


if __name__ == "__main__":
    rates()
    common_signs()
    multiple_rates()
    small_boxes()
    cases()
