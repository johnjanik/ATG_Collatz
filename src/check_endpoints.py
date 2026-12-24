"""Integer verification of the endpoint arc and ninth-moment results.

Default checks use the saved interval peaks. The reproduction target rebuilds
every peak and checks the binaries against independent small enumerations.
"""

import argparse
import csv
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from check_overlap import log2_interval, sets
from endpoint_arcs import count_arcs, rounded

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def read_table(name):
    with (DATA / name).open() as stream:
        rows = csv.reader(stream)
        next(rows)
        return [tuple(map(int, row)) for row in rows]


def threshold_table():
    result = [0]
    for j in range(1, 839):
        old = result[-1]
        result.append(old + (3**old < 1 << j))
    return result


NEED = threshold_table()


def theory():
    def entropy(x, side):
        return (
            -x * log2_interval(x)[1 - side] - (1 - x) * log2_interval(1 - x)[1 - side]
        )

    # Entropy decreases to the right of 1/2. Enclose p, d and the tangent slope.
    lo, hi = log2_interval(3)
    x, u = F(".63092975357145"), F(".63092975357146")
    assert F(1, 2) < x < 1 / hi <= 1 / lo < u
    dl, du = F(".9499555271883"), F(".9499555271884")
    assert dl < entropy(u, 0) < entropy(x, 1) < du
    assert F(".94") < dl and du < F(".94995554")
    assert log2_interval(u / (1 - u))[1] < F(".774")
    assert F(".636") - x < F(".005071")

    # Relative jumps. Use the atanh series for ln(2) with a geometric tail.
    z = F(1, 3)
    assert 2 * (z + z**3 / 3 + z**5 / (5 * (1 - z * z))) < F(".694")
    assert 1 + F("31.5") * F(".907") + (2 * du - 1) / 2 - 1 / (64 * F(".694")) < F(
        "29.998"
    )
    assert 1 + 32 * F(".906244") == F("29.999808")

    # Ninth-moment implication, and the alternative dense-row cutoff.
    d = F(".94995554")
    assert 1 + F(32, 9) * (-1 + 8 * (1 - F(".94"))) < 0
    assert d + F(32, 9) * (d + 8 * d * d + F(".001")) < F("29.99984")
    assert dl + 4 * (dl + 7 * dl**2) > 30
    assert 31 * F(".90642") + 2 * d < F("29.999")
    assert 2 * x - F(".636") > F(".6258595")
    assert entropy(F(".6258595"), 1) < F(".9538")
    assert 32 * F(".9076") + F(".9538") == F("29.997")
    assert d * d + (1 - d) * F(".774") * F(".005071") < F(".902612")
    assert F(".90642") - F(".902612") == F(".003808")

    # At critical weight the numerator increases and the denominator decreases.
    def min_depth(d):
        return (32 * d + 64 * d / 95 - 30) / (31 * (1 - d) - 31 * d / 95)

    assert F(".83659789") < min_depth(dl) < min_depth(du) < F(".83659790")
    assert F(".88067058") < min_depth(dl) / du < min_depth(du) / dl < F(".88067059")
    print("Jump, moment, dense-row and minimum-depth exponents passed rational checks.")


@cache
def extend(end, terminal):
    # Count all completions using terminal conditions at fixed time end.
    v = [int(j == terminal or terminal is None) for j in range(end + 1)]
    for j in range(NEED[end]):
        v[j] = 0
    stop = 50 if terminal is not None else end // 2
    for t in range(end - 1, stop - 1, -1):
        cut = NEED[t]
        v = [0] * cut + [x + y for x, y in zip(v[cut:], v[cut + 1 :])]
    return v


def triangle(n):
    v = {0: 1}
    for i in range(1, n + 1):
        v = {j: v.get(j, 0) + v.get(j - 1, 0) for j in range(NEED[i], i + 1)}
    return v


def initial_second(m, k, h):
    v = {k: 1}
    for j in range(1, h + 1):
        v = {
            t: v.get(t - 1, 0) + v.get(t, 0)
            for t in range(max(k, NEED[m + j]), k + j + 1)
        }
    return sum(v.values())


def verify_widths(m, h, n, bits):
    """Reconstruct each extremal rounding error using closed-form odd phases.

    For 3^w * u = -1 mod 2^r one has u=(2^r * inverse(2^r mod 3^w)-1)/3^w.
    Work in numerator units so no floating point decisions enter the certificate.
    """
    q = 1 << (m + h)
    grid = 1 << bits
    errors = {0: (0, 0)}
    offsets = []
    for i in range(n):
        nxt = {}
        for w in range(i + 1, NEED[i + 1] - 1, -1):
            faces = []
            if w in errors:
                faces.extend(errors[w])
            shift = 0
            if w - 1 in errors:
                e = 1 << (m + h - i)
                z = 3**w
                residue = (e * pow(e, -1, z) - 1) // z
                phase = residue * (1 << i) * grid
                l, r = errors[w - 1]
                diff = 2 * phase + l + r - sum(faces)
                base, rem = divmod(diff, 2 * q)
                shift = base + int(rem >= q)
                faces.extend([l + phase - shift * q, r + phase - shift * q])
            nxt[w] = min(faces), max(faces)
            offsets.append(shift % grid)
        errors = nxt
    widths = {}
    for w, (lo, hi) in errors.items():
        # A semi-open interval of this length contains at most ceil(length)
        # possible integer grid points, also when it wraps through zero.
        width = -((-grid * (1 << m) - hi + lo) // q)
        widths[w] = min(grid, width)
    assert (offsets, widths) == rounded(m, h, n, bits)
    return widths


def certificate():
    rows = read_table("prefix_bounds.csv")
    assert [(r[0], r[1]) for r in rows] == [
        (m, k) for m in range(365, 420) for k in range(NEED[m], 636 * m // 1000 + 1)
    ]
    at50 = triangle(50)
    arc_rows = read_table("endpoint_arcs.csv")
    groups = defaultdict(list)
    for m, h, n, bits, w, total, width, peak in arc_rows:
        groups[m, h, n, bits].append((w, total, width, peak))
    used = set()
    margins = {}
    for m, k, a, b, h, bh, n, bits, u in rows:
        end = extend(m, k)
        assert a == sum(num * end[w] for w, num in at50.items())
        assert b == extend(2 * m, None)[k]
        assert bh == initial_second(m, k, h)
        if not h:
            assert (n, bits, u) == (0, 0, a)
        else:
            assert n == 50 and 1 <= h <= bits <= 25
            key = m, h, n, bits
            used.add(key)
            bucket = groups[key]
            assert [row[0] for row in bucket] == sorted(at50)
            widths = verify_widths(*key)
            bound = 0
            for w, total, width, peak in bucket:
                assert at50[w] == total and width == widths[w]
                assert 0 < peak <= total and peak * (1 << bits) >= total * width
                bound += min(total, peak * bh) * end[w]
            assert bound == u
        # Upper price in bits = (3/(2*95))*log_2(U^2945 a^95 bh^31 b^64).
        ll = [log2_interval(t) for t in (u, a, bh, b)]

        def price(side, ll=ll):
            return F(3, 190) * sum(v[side] * i for v, i in zip(ll, (2945, 95, 31, 64)))

        margins[m, k] = (45 * m - price(1), 45 * m - price(0))
        assert margins[m, k][0] > F(".577")
    assert used == set(groups)
    assert len(rows) == 109 and sum(bool(r[4]) for r in rows) == 83
    assert len(arc_rows) == 1577
    assert min(margins, key=margins.get) == (418, 265)
    for key, x in [
        ((365, 232), "7.630"),
        ((401, 255), "8.611"),
        ((409, 260), "2.590"),
        ((412, 262), "2.680"),
        ((417, 265), "4.080"),
        ((419, 266), "5.699"),
        ((418, 265), ".577"),
    ]:
        lo, hi = margins[key]
        assert F(x) - F(1, 2000) < lo <= hi < F(x) + F(1, 2000)
    print("109 pairs at m=365..419 passed the price check using the saved peaks.")
    print(
        "83 nontrivial arc certificates, 1,577 weight classes, minimum margin >0.577 bits."
    )


def carry_example():
    # Page 3. Compare the low bits with and without the carry from the sum.
    m, h, t = 19, 5, 239
    q, mod = 1 << m, 1 << (m + h)
    terms = []
    for i in range(m):
        if t & 1:
            terms.append((-(1 << i) * pow(3, -len(terms) - 1, mod)) % mod)
            t = (3 * t + 1) // 2
        else:
            t //= 2
        assert len(terms) >= NEED[i + 1]
    v = sum(terms) % mod
    assert len(terms) == 12 and t == 244
    assert v == 6291695 == 239 + 12 * q
    assert (-(3**12) * (v // q)) % 32 == t % 32 == 20
    assert sum(z // q for z in terms) % 32 == 6


def collisions():
    data = read_table("endpoint_collisions.csv")
    for m, k, moment in [(19, 12, 12342), (30, 19, 3641851), (38, 24, 366015599)]:
        rows = [r for r in data if r[0] == m]
        h = rows[0][2]
        # Compute floor(m H(k/m)) by exact comparisons.
        denom = k**k * (m - k) ** (m - k)
        assert denom << h <= m**m < denom << (h + 1)
        count = triangle(m)[k]
        size = sum(v * c for *_, v, c in rows)
        assert all(r[:5] == (m, k, h, count, size) for r in rows)
        assert all(1 <= v <= 1 << (m - h) and c > 0 for *_, v, c in rows)
        assert sum(v**9 * c for *_, v, c in rows) == moment < 1 << h
        if m == 19:
            _, x, _ = sets(m, k)
            assert Counter(Counter(t % (1 << h) for t in x).values()) == {
                v: c for *_, v, c in rows
            }
    assert len(data) == 7
    print("The three projection histograms and their ninth moments passed.")


def small_test(binaries):
    # Direct scan of starts, no transfer polynomial or suffix recursion.
    for m, k, h, n in (
        (6, 4, 2, 3),
        (7, 5, 2, 6),
        (8, 6, 3, 5),
        (9, 6, 4, 7),
        (10, 7, 6, 8),
        (12, 8, 7, 10),
        (13, 9, 6, 12),
    ):
        q = 1 << m
        b = 1 << h
        modulus = q * b
        _, x, y = sets(m, k)
        true_hist = Counter(Counter(v % b for v in x).values())
        if binaries:
            proc = subprocess.check_output(
                [ROOT / "build/endpoint_collisions", str(m), str(k), str(h)], text=True
            )
            got = [tuple(map(int, r)) for r in csv.reader(proc.splitlines())]
            assert true_hist == {v: c for *_, v, c in got}
        bpool = {v % b for v in y}
        assert len(bpool) == initial_second(m, k, h)
        popular = Counter((v - t) % b for v in bpool for t in x)
        ranks = Counter((v - t) % q for t in x for v in y)
        ninth = sum(v**9 for v in ranks.values())
        power = sum(v**32 for v in ranks.values())
        # Compute every conditional mean with common denominator 2^m.
        max_mean = [0] * q
        row_min = {t: len(x) for t in x}
        for level in range(m + 1):
            step = 1 << level
            freq = Counter(t % step for t in x)
            bcount = len({v % step for v in y})
            for t in x:
                row_min[t] = min(row_min[t], bcount * freq[t % step])
            energy = bcount**8 * sum(c**9 for c in freq.values())
            assert ninth <= len(y) * energy
            assert power**9 <= len(y) ** 9 * energy**32
            totals = [0] * step
            for shift, rank in ranks.items():
                totals[shift % step] += rank
            for shift in range(q):
                max_mean[shift] = max(max_mean[shift], step * totals[shift % step])
        # At all possible first-crossing thresholds verify (8), (9), (11).
        assert ninth <= len(y) * (m + 1) ** 8 * sum(j**8 for j in row_min.values())
        count = 0
        for num, mult in sorted(Counter(max_mean).items(), reverse=True):
            count += mult
            kept = sum(2 * q * (m + 1) * j >= num for j in row_min.values())
            assert num * count <= 2 * q * len(y) * kept and num <= 2 * q * kept
            assert num**9 * count <= q**9 * ninth
        if not binaries:
            continue
        for bits in (h + 1, h + 4):
            # Exhaustively generate valid prefix input residues and their
            # exact circle positions by a forward Collatz walk.
            grid = 1 << bits
            offsets, _ = rounded(m, h, n, bits)
            shift = iter(offsets)
            table = {
                (i, w): next(shift)
                for i in range(1, n + 1)
                for w in range(i, NEED[i] - 1, -1)
            }
            rounded_hist = defaultdict(Counter)
            angles = defaultdict(list)
            for a in range(1 << n):
                state = a
                w = pos = 0
                for j in range(1, n + 1):
                    if state % 2:
                        state = (3 * state + 1) // 2
                        w += 1
                        if w >= NEED[j]:
                            pos += table[j, w]
                    else:
                        state //= 2
                    if w < NEED[j]:
                        break
                else:
                    # 2^n state = 3^w a + C_prefix
                    theta = (a - (state << n) * pow(3**w, -1, modulus)) % modulus
                    angles[w].append(theta)
                    rounded_hist[w][pos % grid] += 1
            result = count_arcs(m, h, n, bits)
            cap = 0
            for *_, w, total, width, peak in result:
                assert total == len(angles[w])
                direct = max(
                    sum((p - r) % modulus < q for p in angles[w]) for r in angles[w]
                )
                assert direct <= peak
                assert peak == max(
                    sum(
                        count
                        for p, count in rounded_hist[w].items()
                        if (p - r) % grid < width
                    )
                    for r in rounded_hist[w]
                )
                # Direct enumeration of suffix parity strings.
                tail = 0
                for mask in range(1 << (m - n)):
                    weight = w
                    for j in range(m - n):
                        weight += (mask >> j) & 1
                        if weight < NEED[n + j + 1]:
                            break
                    else:
                        tail += int(weight == k)
                cap += min(total, len(bpool) * peak) * tail
            assert max(popular.values()) <= cap
    print(
        "Small rank moments, projections and prefix bounds passed."
        if not binaries
        else "Both endpoint counters matched independent direct tests on seven small instances."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    theory()
    carry_example()
    collisions()
    certificate()
    small_test(args.binaries)
