"""Independent checks of arithmetic separation and both endpoint counters."""

import argparse
import csv
import math
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from check_overlap import log2_interval
from separation import lattice

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CASES = [(19, 12, 11, 12), (30, 19, 20, 19), (38, 24, 27, 26), (41, 26, 30, 29)]


def read(name):
    with (DATA / (name + ".csv")).open() as stream:
        rows = csv.reader(stream)
        next(rows)
        return list(rows)


def verify_h(m, k, h):
    denominator = k**k * (m - k) ** (m - k)
    assert denominator << h <= m**m < denominator << (h + 1)


def constants():
    lo, hi = log2_interval(3)
    x, y = F(".63092975357"), F(".63092975358")
    assert x < 1 / hi < 1 / lo < y
    dl, du = F(".9499555271"), F(".9499555272")
    assert dl < -y * log2_interval(y)[1] - (1 - y) * log2_interval(1 - y)[1]
    assert -x * log2_interval(x)[0] - (1 - x) * log2_interval(1 - x)[0] < du
    assert dl + 8 * dl * (1 - du) > F("1.33027571")
    assert du + 8 * du * (1 - dl) < F("1.33027572")
    assert F("1.35031130") < 8 - 7 * du < 8 - 7 * dl < F("1.35031132")
    assert 8 * (1 - du) ** 2 > F(".0200355")
    # 1/16 exceeds alpha*sigma - H(sigma) at its upper endpoint.
    s = F(".636")
    a = -s * log2_interval(s)[1] - (1 - s) * log2_interval(1 - s)[1]
    assert hi * s - a < F(".0622") < F(1, 16)
    assert 9 * du * F(1, 16) < F(".535")

    # Lower obstruction to dropping the remainder in Theorem 9.
    def entropy_interval(z):
        left, right = log2_interval(z)
        left1, right1 = log2_interval(1 - z)
        return -z * right - (1 - z) * right1, -z * left - (1 - z) * left1

    # Printed rows in Corollary 10, in millionths.
    for slope, e6, beta6, loss6 in [
        (".632", 1696, 572, 5149),
        (".634", 4866, 1657, 14913),
        (".636", 8036, 2762, 24862),
    ]:
        s = F(slope)
        amin, amax = entropy_interval(s)
        emin, emax = s * lo - 1, s * hi - 1
        # The remaining density decreases with e, and entropy decreases above 1/2.
        zmin, zmax = (s - emax) / (1 - emax), (s - emin) / (1 - emin)
        assert zmax > zmin > y
        fmin = (1 - emax) * entropy_interval(zmax)[0]
        fmax = (1 - emin) * entropy_interval(zmin)[1]
        bmin, bmax = emin + fmin - amax, emax + fmax - amin
        assert bmin > F(1, 8000)
        for left, right, rounded in [
            (emin, emax, e6),
            (bmin, bmax, beta6),
            (9 * bmin, 9 * bmax, loss6),
        ]:
            assert round(10**6 * left) == round(10**6 * right) == rounded
        if s == F(".636"):
            assert F(".0080361504586") < emin < emax < F(".0080361504587")
            assert F(".00276249044") < bmin < bmax < F(".00276249046")
            assert 9 * bmin > F(".0248624") and bmin - F(1, 9000) > F(".00265137")
    # Check the first admissible entropy depth where nine distinct rows can fit.
    for m in range(1, 61):
        for k in range(1, 636 * m // 1000 + 1):
            if 3**k < 1 << m:
                continue
            h = (m**m // (k**k * (m - k) ** (m - k))).bit_length() - 1
            assert m - h <= 3 or (m, k, h) == (60, 38, 56)
    print(
        "Entropy constants, the one-sixteenth cut and the remainder loss passed rational checks."
    )


def check_separation():
    records = read("separation")
    last = max(int(row[3]) for row in records)
    # Independently count words by their number of zeros.
    by_zero = {0: 1}
    totals = [1]
    for length in range(1, last + 1):
        by_zero = {
            z: by_zero.get(z, 0) + by_zero.get(z - 1, 0)
            for z in range(length + 1)
            if 3 ** (length - z) >= 1 << length
        }
        totals.append(sum(by_zero.values()))
        if length == 60:
            assert by_zero[22] == 290838337577435
    cases = []

    for row in records:
        m, k, h, n = map(int, row[:4])
        limit, v, b, w, t, prefixes = (int(z, 16) for z in row[4:])
        cases.append((m, k))
        verify_h(m, k, h)
        q, d = 1 << m, 3**k
        assert q <= d and 1000 * k <= 636 * m
        assert limit == d * (3 * q - 3 + k) // (3 * q << h)
        assert 0 < v <= limit < w and 0 <= t < b
        assert w * b + v * t == d
        step = pow(2, m + h - n, d)
        assert any(
            (step * v - sign * b) % d == 0 and (step * w + sign * t) % d == 0
            for sign in (1, -1)
        )
        assert 3 * b * (1 << n) > k * d and 3 * (1 << n) > k
        assert totals[n] == prefixes
        if m == 16384 and k == 10338:
            assert (h, n) == (15563, 837)
            lo, hi = log2_interval(prefixes)
            assert F("296.97") < 8 * (m - h - hi) < 8 * (m - h - lo) < F("296.98")
    expected = []
    for m in [41] + [1 << i for i in range(7, 15)]:
        expected.extend(
            (m, k)
            for k in range(636 * m // 1000 + 1)
            if (3 ** (k - 1) < 1 << m <= 3**k if k else False) or k == 636 * m // 1000
        )
    assert cases == expected
    for d in (3, 9, 27, 81):
        for step in range(1, d):
            if math.gcd(step, d) > 1:
                continue
            best = d
            for limit in range(1, d):
                best = min(best, step * limit % d, (-step * limit) % d)
                assert lattice(d, step, limit)[1] == best
    print(f"{len(records)} integer lattice certificates through length 16,384 passed.")


def histogram(rows):
    answer = {}
    for *_, j, f in rows:
        assert j > 0 and f > 0 and j not in answer
        answer[j] = f
    return answer


def folded(m, h, masks):
    projected = Counter()
    for z, f in masks.items():
        points = {j % (1 << (m - h)) for j in range(z.bit_length()) if (z >> j) & 1}
        projected[len(points)] += f
    return projected


def profile():
    groups = defaultdict(list)
    lifts = defaultdict(list)
    earlier = defaultdict(list)
    for name, store in [
        ("endpoint_collisions", earlier),
        ("entropy_lifts", lifts),
        ("entropy_fibers", groups),
    ]:
        for record in read(name):
            row = tuple(map(int, record))
            store[row[0]].append(row)
    assert list(groups) == list(lifts) == [m for m, *_ in CASES]
    for m, k, cut, other in CASES:
        row = [1]
        for j in range(1, m + 1):
            row = [
                (x + y) if 3**i >= 1 << j else 0
                for i, (x, y) in enumerate(zip([0] + row, row + [0]))
            ]
        total = row[k]
        size = groups[m][0][5]
        carry = groups[m][0][6]
        assert 0 < size <= total and 0 <= carry <= total
        assert {r[3] for r in groups[m]} == set(range(m - 16, m + 1))
        data = {}
        previous = None
        for h in range(m - 16, m + 1):
            entries = [r for r in groups[m] if r[3] == h]
            assert all(r[:7] == (m, k, cut, h, total, size, carry) for r in entries)
            f = histogram(entries)
            assert sum(j * count for j, count in f.items()) == size
            assert sum(f.values()) <= 1 << h and max(f) <= 1 << (m - h)
            moment = sum(j**9 * count for j, count in f.items())
            distinct = sum(math.perm(j, 9) * count for j, count in f.items())
            assert distinct <= moment
            assert (moment - 8**8 * size) * math.factorial(9) <= 9**9 * distinct
            if previous is not None:
                assert moment <= previous <= 2**8 * moment
            previous = moment
            data[h] = f
        depth = lifts[m][0][3]
        verify_h(m, k, depth)
        carry2 = lifts[m][0][5]
        assert all(r[:6] == (m, k, other, depth, total, carry2) for r in lifts[m])
        mask_counts = histogram(lifts[m])
        assert 0 <= carry2 <= total and max(mask_counts) < 65536
        # Fold the independently computed, unreduced masks modulo 2^m.
        assert folded(m, depth, mask_counts) == data[depth]
        if m < 41:
            assert histogram(earlier[m]) == data[depth]
        if m == 41:
            assert (size, total) == (1899374829, 1899474678)
            assert (
                sum(j.bit_count() * f for j, f in mask_counts.items()) == total - 6623
            )
            assert data[depth] == {1: 1894344080, 2: 2513972, 3: 935}
            assert (carry, carry2) == (955532427, 952994607)
            assert sum(f for j, f in data[32].items() if j >= 9) == 3
            assert max(data[33]) == 8 and max(data[32]) == 10
            assert sum(math.perm(j, 9) * f for j, f in data[32].items()) == 4354560
        moment = sum(j**9 * count for j, count in data[depth].items())
        assert moment < 1 << depth
        print(f"m={m}, h={depth}, T9={moment}. Both archived counts agree.")


def smooth(number):
    assert number > 0
    remainder = number
    for prime in (2, 3):
        while remainder % prime == 0:
            remainder //= prime
    return number // remainder


def separated(a, b):
    t, x, c = (abs(v - w) for v, w in zip(a, b))
    num = t // smooth(t) * c
    den = 3**26 * smooth(x)
    # Exact threshold bracket verified once at the start of witnesses().
    if num * 100000 <= 100355 * den:
        return False
    if num * 100000 >= 100356 * den:
        return True
    return num**8000 > den**8000 << 41


def witnesses():
    assert 100355**8000 < 100000**8000 << 41 < 100356**8000
    q = 1 << 41
    d = 3**26
    inv = pow(d, -1, 1 << 31)
    claims = {}
    chosen = {}
    inputs = set()
    for row in read("entropy_witnesses"):
        m, k, h, address, size, x = map(int, row)
        assert (m, k, h) == (41, 26, 31)
        assert x not in inputs and 0 <= x < q
        inputs.add(x)
        t = x
        weight = c = 0
        for step in range(41):
            if t & 1:
                t = (3 * t + 1) // 2
                weight += 1
                c = 3 * c + (1 << step)
            else:
                t //= 2
            assert 3**weight >= 1 << (step + 1)
        assert weight == 26 and q * t == d * x + c
        assert (-inv * t) % (1 << h) == address
        assert size >= 9 and claims.setdefault(t % (1 << h), size) == size
        if t % q not in chosen or x < chosen[t % q][1]:
            chosen[t % q] = t, x, c
    assert (len(inputs), len(chosen)) == (3897, 3896)
    for depth in (31, 32):
        groups = defaultdict(list)
        for z, entry in chosen.items():
            groups[z % (1 << depth)].append(entry)
        if depth == 31:
            assert {c: len(g) for c, g in groups.items()} == claims
        target = {
            int(j): int(f)
            for m, _, _, h, _, _, _, j, f in read("entropy_fibers")
            if int(m) == 41 and int(h) == depth and int(j) >= 9
        }
        assert Counter(len(g) for g in groups.values() if len(g) >= 9) == target
        total = passing = edges = ok = 0
        maxima = Counter()
        for group in groups.values():
            if len(group) < 9:
                continue
            tests = {pair: separated(*pair) for pair in combinations(group, 2)}
            good = sum(
                all(tests[pair] for pair in combinations(subset, 2))
                for subset in combinations(group, 9)
            )
            total += math.comb(len(group), 9)
            passing += good
            edges += len(tests)
            ok += sum(tests.values())
            # Verify the exact maximum clique size in each candidate class.
            maximum = next(
                size
                for size in range(len(group), 0, -1)
                if any(
                    all(tests[pair] for pair in combinations(subset, 2))
                    for subset in combinations(group, size)
                )
            )
            maxima[maximum] += 1
        if depth == 31:
            assert (total, passing, edges, ok) == (700, 0, 15715, 8787)
            assert maxima == {2: 2, 3: 114, 4: 239, 5: 71, 6: 4}
        else:
            assert (total, passing, edges, ok) == (12, 0, 117, 56)
            assert maxima == {3: 1, 4: 2}
        print(
            f"At h={depth}, {passing}/{total} unordered sets pass all 36 tests. Largest clique among candidate classes is {max(maxima)}."
        )


def binary_rows(name, *options):
    result = subprocess.check_output(
        [ROOT / "build" / name, *map(str, options)], text=True
    )
    return [tuple(map(int, row)) for row in csv.reader(result.splitlines())]


def direct(m, k, n, h, binaries):
    # Scan inputs, computing the true endpoint and the inverse addresses separately.
    q = 1 << m
    parts = defaultdict(lambda: (set(), set()))
    endpoints = set()
    masks = defaultdict(int)
    count = carries = 0
    for x in range(q):
        a = x
        v = first = second = 0
        for i in range(m):
            if a & 1:
                v += 1
                value = (1 << i) * pow(3, -v, q * q)
                if i < n:
                    first -= value
                else:
                    second -= value
                a = (3 * a + 1) // 2
            else:
                a //= 2
            if 3**v < 1 << (i + 1):
                break
            if i + 1 == n:
                before = v
        else:
            if v != k:
                continue
            count += 1
            p, s = first % (q * q), second % (q * q)
            bit = (p % q + s % q) // q
            carries += bit
            assert (p + s) % q == x
            assert (p // q + s // q + bit) % q == (-pow(3, -k, q) * a) % q
            parts[before][0].add(p // q)
            parts[before][1].add(s // q)
            endpoints.add(a % q)
            masks[a % (1 << h)] |= 1 << (a >> h)
    assert count
    truth = {-pow(3, -k, q) * x % q for x in endpoints}
    sums = set()
    for left, right in parts.values():
        sums.update((p + s) % q for p in left for s in right)
    assert truth <= sums | {(z + 1) % q for z in sums}
    assert sums <= truth | {(z - 1) % q for z in truth}
    fibers = binary_rows("entropy_fibers", m, k, n, 0, 0) if binaries else []
    for j in range(m + 1):
        target = Counter(Counter(t % (1 << j) for t in truth).values())
        approx = Counter(z % (1 << j) for z in sums)
        t9 = sum(i**9 * f for i, f in target.items())
        approx9 = sum(i**9 for i in approx.values())
        assert approx9 <= 512 * t9 and t9 <= 512 * approx9
        if binaries:
            selected = [r for r in fibers if r[3] == j]
            assert histogram(selected) == target
            assert all(
                r[:7] == (m, k, n, j, count, len(endpoints), carries) for r in selected
            )
    if binaries:
        actual = binary_rows("entropy_lifts", m, k, n, h, min(3, h))
        assert histogram(actual) == Counter(masks.values())
        assert all(r[:6] == (m, k, n, h, count, carries) for r in actual)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Checks require assertions")
    constants()
    check_separation()
    profile()
    witnesses()
    for case in (
        (5, 4, 2, 4),
        (6, 4, 3, 3),
        (7, 5, 4, 5),
        (8, 6, 5, 6),
        (10, 7, 4, 8),
        (12, 8, 7, 9),
        (14, 9, 9, 12),
        (19, 12, 11, 18),
    ):
        direct(*case, args.binaries)
    print(
        "Eight direct enumeration tests passed, including the split and carry identities."
    )
