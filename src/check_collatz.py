"""Finite checks for the research note on Collatz and arithmetic tensor geometry.

Run with Python 3.10+ and its standard library. All acceptance tests are integer or
rational comparisons. The proofs of the general statements are in the note.
"""

import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def step(t):
    return (3 * t + 1) // 2 if t & 1 else t // 2


def odd_step(x):
    z = 3 * x + 1
    b = (z & -z).bit_length() - 1
    return b, z >> b


def character():
    # Character of 2^j mod 9 is exp(-pi*i*j/3). The real projection
    # for +j is tabulated below as 2 - cos(j*pi/3) - sin(j*pi/3)/sqrt(3).
    log = {pow(2, j, 9): j for j in range(6)}
    assert len(log) == 6
    cos2 = [2, 1, -1, -2, -1, 1]
    sin2 = [0, 1, 1, 0, -1, -1]
    f = [2 - F(c + s, 2) for c, s in zip(cos2, sin2)]
    assert f[1:] + f[:1] == [1, 2, 3, 3, 2, 1]
    assert all(f[j % 6] <= j for j in range(1, 7))
    assert sum(F(2 ** (6 - j), 63) * f[j % 6] for j in range(1, 7)) == F(5, 3)
    assert 22**3 < 2**5 * 7**3
    for x in range(1, 200000, 2):
        b, y = odd_step(x)
        assert (log[(3 * x + 1) % 9] - log[y % 9]) % 6 == b % 6
    print("Character projection and all odd starts below 200000 passed.")


def parity():
    for m in range(1, 17):
        seen = set()
        for x in range(1 << m):
            y, w = x, 0
            for i in range(m):
                w += (y & 1) << i
                y = step(y)
            seen.add(w)
            k = w.bit_count()
            assert y * (2**m) <= x * 3**k + (3**m - 2**m)
            if y >= (1 << (m - 1)):
                assert 3**k * 2**m + 3**m > 2 ** (2 * m - 1)
        assert len(seen) == 1 << m
    print("All parity words through length 16 and the endpoint bound passed.")


def check_orbits():
    # A finite segment stops just before the first repeated point.
    # Distinct starts allow the exact same shell count plus m end effects.
    orbit_total = 0
    for x in range(1, 20001):
        z, seen, seq = x, set(), []
        while z not in seen:
            seen.add(z)
            seq.append(z)
            z = step(z)
        orbit_total += len(seq)
        shells = {}
        for z in seq:
            m = z.bit_length()
            shells[m] = shells.get(m, 0) + 1
        for m, count in shells.items():
            if count <= m:
                continue
            n_edges = sum(u < 2**m and v >= 2 ** (m - 1) for u, v in zip(seq, seq[m:]))
            assert count <= n_edges + m
    print(
        "Shell injection passed on 20000 finite trajectories,",
        orbit_total,
        "visits counted across starts.",
    )


def shell_bound(m):
    # A relevant start has T^m(x) >= 2^(m-1) so 3^k + (3/2)^m > 2^(m-1).
    k = next(j for j in range(m + 1) if (3**j << m) + 3**m > 2 ** (2 * m - 1))
    return sum(comb(m, j) for j in range(k, m + 1))


def certify():
    # For m>=5, (3/4)^m < 1/4, so k > (m-2)/log2(3) > 5(m-2)/8.
    assert 3**5 < 2**8
    a = F(16, 15)
    r = (1 + a**8) / (2 * a**5)
    assert a**10 < 2 and r < F(97, 100)
    tail = 2 * F(97, 100) ** 400 / (1 - F(97, 100))
    for K, limit in [(55, F(94, 100)), (71, F(497, 1000))]:
        bound = sum(F(shell_bound(m), 2**m) for m in range(K + 1, 400)) + tail
        assert bound < limit
        print(f"For states >= 2^{K}, correction < {limit} (bound {float(bound):.10f}).")


def word_counts(n):
    # Count paths staying on the safe side of 3^k >= 2^t at every prefix.
    counts = [1]
    for t in range(1, n + 1):
        new = [0] * (t + 1)
        for k, c in enumerate(counts):
            for j in (k, k + 1):
                if 3**j >= 2**t:
                    new[j] += c
        counts = new
    return counts


def direct_count(m):
    first = second = first_min = second_min = 0
    threshold = next(j for j in range(m + 1) if 3**j >= 2**m)
    for x in range(1 << m, 2 << m):
        z, k = x, 0
        for t in range(1, 2 * m + 1):
            k += z & 1
            z = step(z)
            if z < x:
                break
            if t == m:
                first += 1
                at_min = k == threshold
                first_min += at_min
        else:
            second += 1
            second_min += at_min
    return first, second, first_min, second_min


def compare():
    path = DATA / "window_counts.csv"
    print("m    1 block     2 blocks   fresh-bit prediction   ratio")
    with path.open() as f:
        rows = list(csv.reader(f))[1:]
    assert [int(row[0]) for row in rows] == list(range(8, 35))
    with (DATA / "address_counts.csv").open() as f:
        addresses = {int(r["m"]): r for r in csv.DictReader(f)}
    assert sorted(addresses) == list(range(8, 23))
    for row in rows:
        m, k, first, second, first_min, second_min = map(int, row)
        counts = word_counts(m)
        assert (sum(counts), counts[k]) == (first, first_min)
        assert 3 ** (k - 1) < 2**m <= 3**k
        if m <= 18:
            assert direct_count(m) == (first, second, first_min, second_min)
        # Check that throughout this finite horizon, staying above x
        # is equivalent to 3^k >= 2^t at all prefixes for x >= 2^m.
        # A first subcritical prefix cannot be rescued by +1 corrections.
        Q = 2**m
        for t in range(1, 2 * m + 1):
            h = max(j for j in range(t + 1) if 3**j < 2**t)
            assert (3 * Q + 1) ** h < 2**t * Q**h
        pred = F(sum(word_counts(2 * m)), Q)
        if m in addresses:
            r = addresses[m]
            assert int(r["h_1"]) == second
            assert int(r["total_words"]) == pred * Q
            assert int(r["min"]) <= second <= int(r["max"])
            assert int(r["min"]) <= pred <= int(r["max"])
        print(
            f"{m:2} {first:10} {second:12} {float(pred):20.3f} {float(second / pred):9.6f}"
        )


def positive_determinant(matrix):
    # Fraction-free elimination for the strictly positive minors in the note.
    last = 1
    for j in range(len(matrix) - 1):
        pivot = matrix[j][j]
        assert pivot > 0
        for r in range(j + 1, len(matrix)):
            for c in range(j + 1, len(matrix)):
                n = pivot * matrix[r][c] - matrix[r][j] * matrix[j][c]
                assert n % last == 0
                matrix[r][c] = n // last
        last = pivot
    return matrix[-1][-1] > 0


def check_lift():
    for m in range(2, 9):
        Q = 2**m
        k = next(j for j in range(m + 1) if 3**j >= Q)
        D = 3**k
        A, V = [], []
        for a in range(Q):
            t, weight, viable, extend = a, 0, True, True
            for j in range(1, m + 1):
                weight += t & 1
                t = step(t)
                viable &= 3**weight >= 2**j
                extend &= D * 3**weight >= Q * 2**j
            if viable and weight == k:
                A.append(t)
            if extend:
                V.append(a)
        for u in (0, 1, Q - 1):
            for t in A:
                for v in V:
                    z = t + D * u - v
                    assert comb(z + Q - 1, Q - 1) % 2 == (z % Q == 0)
        r = min(len(set(A)), len(V))
        mat = [
            [comb(t + D - v + Q - 1, Q - 1) for v in V[:r]] for t in sorted(set(A))[:r]
        ]
        assert r and positive_determinant(mat)
    print("Binomial lift parity and full minors passed through m=8.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required. Run without -O.")
    character()
    parity()
    check_orbits()
    certify()
    check_lift()
    compare()
