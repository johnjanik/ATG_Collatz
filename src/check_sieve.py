"""Check the low-bit exclusion tree by scanning candidate input residues directly."""

import argparse
import csv
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, pairwise
from pathlib import Path
from subprocess import check_output

ROOT = Path(__file__).resolve().parents[1]


def smooth(n):
    a = abs(n)
    assert a
    for p in (2, 3):
        while a % p == 0:
            a //= p
    return abs(n) // a


def edge(d, a, b):
    v, x, c = (abs(r - s) for r, s in zip(a, b))
    return x and v and (v // smooth(v)) * c > d * smooth(x)


def literal(m, k, h, target, mode):
    """Compute suffix extrema by dynamic programming, recompute x at every node."""
    q, H, d = 1 << m, 1 << h, 3**k
    period = q // H

    @cache
    def bounds(i, w):
        if w > k or 3**w < 1 << i or w + m - i < k:
            return None
        if i == m:
            return 0, 0
        options = []
        for bit in (0, 1):
            pair = bounds(i + 1, w + bit)
            if pair is not None:
                extra = (1 << i) * 3 ** (k - w - 1) if bit else 0
                options.extend(x + extra for x in pair)
        return min(options), max(options)

    mi, ma = bounds(0, 0)
    labels = []
    for v in range((d + ma // q) // H + 1):
        t = q * H * v
        for dx in range((t - mi) // d + 1, (t - ma - 1) // d, -1):
            labels.append((v, dx, t - d * dx))

    def keep(items):
        for forbidden in range(3):
            part = [r for r in items if r[0] % 3 != forbidden]
            if len({v % period for v, *_ in part}) < target:
                continue
            if not mode or len(items) > 48:
                return True
            coloring = []
            for r in part:
                for group in coloring:
                    if all(
                        (r[0] - s[0]) % period == 0 or not edge(d, r, s) for s in group
                    ):
                        group.append(r)
                        break
                else:
                    coloring.append([r])
                if len(coloring) >= target:
                    return True
        return False

    def allowed(i, A, label):
        _v, dx, raw = label
        x = (A + dx) % (1 << i)
        t = x
        w = 0
        for j in range(1, i + 1):
            if t % 2:
                w += 1
                t = (3 * t + 1) // 2
            else:
                t //= 2
            if 3**w < 1 << j:
                return False
        pair = bounds(i, w)
        if not pair:
            return False
        start = ((t << i) - 3**w * x) * 3 ** (k - w)
        return max(pair[0] + start, raw) <= min(pair[1] + start, raw + d - 1)

    counts = [0] * (m + 1)

    def walk(i, A, parents):
        left = [r for r in parents if allowed(i, A, r)]
        if not keep(left):
            return
        counts[i] += 1
        if i < m:
            walk(i + 1, A, left)
            walk(i + 1, A + (1 << i), left)

    walk(0, 0, labels)
    return len(labels), counts


def viable(m, k):
    """Replay the shortcut map on every initial residue."""
    q = 1 << m
    d = 3**k
    for x in range(q):
        t = x
        w = 0
        for i in range(1, m + 1):
            if t % 2:
                w += 1
                t = (3 * t + 1) // 2
            else:
                t //= 2
            if 3**w < 1 << i:
                break
        else:
            if w == k:
                yield t, x, q * t - d * x


def direct(m, k, h, target, mode):
    """Count real solution prefixes. Each must survive the outer approximation."""
    groups = defaultdict(dict)
    q, d = 1 << m, 3**k
    for t, x, C in viable(m, k):
        groups[t % (1 << h)].setdefault(t % q, (t, x, C))
    real = []
    for c, items in groups.items():
        if len(items) < target:
            continue
        if not mode or any(
            all(edge(d, a, b) for a, b in combinations(sub, 2))
            for sub in combinations(items.values(), target)
        ):
            real.append(q * c // d)
    return [len({a % (1 << i) for a in real}) for i in range(m + 1)]


def check_remainders():
    """Test the full-depth interval in Section 18 before any tuple pruning."""
    nonzero_shifts = 0
    # Include weights above the research range to exercise wider remainder bins.
    for m, k, h in [(10, 7, 5), (12, 9, 7), (14, 11, 8), (13, 12, 7), (19, 12, 18)]:
        q, H, d = 1 << m, 1 << h, 3**k
        period = q // H
        words = {x: (t, C) for t, x, C in viable(m, k)}
        true = defaultdict(set)
        for t, _ in words.values():
            true[t % H].add((t // H) % period)
        # Generate (15) once, using the larger bound C <= kD/3.
        labels = []
        for v in range((d + k * d // (3 * q)) // H + 1):
            z, r = divmod(q * H * v, d)
            for j in range(-1, k // 3 + 1):
                labels.append((v, z - j, r + d * j))
        bits = (d - 1).bit_length() - m
        assert q << bits >= d
        empty = set()
        for c in range(H):
            A, phi = divmod(q * c, d)
            wanted = true.get(c, empty)
            retained = [set() for _ in range(bits + 1)]
            exact = set()
            for v, dx, rho in labels:
                wrap, x = divmod(A + dx, q)
                if x not in words:
                    continue
                t, C = words[x]
                other = C - rho
                if not 0 <= other < d:
                    continue
                shift, rem = divmod(other - phi, q)
                assert rem == 0 and -1 <= wrap <= 2
                assert t == c + H * v + shift - wrap * d
                nonzero_shifts += bool(shift)
                for b in range(bits + 1):
                    if (other << b) // d != (phi << b) // d:
                        break
                    assert (abs(shift) * q << b) < d
                    retained[b].add(v % period)
                    if b == bits:
                        assert shift == 0
                        if not wrap:
                            exact.add(v % period)
            assert exact == wanted
            assert all(a >= b for a, b in pairwise(retained))
    assert nonzero_shifts > 0
    print("Full-depth labels recovered every genuine class on five small cases.")


def check(binaries):
    check_remainders()
    rows = defaultdict(list)
    with (ROOT / "data/entropy_sieve.csv").open() as f:
        reader = csv.reader(f)
        next(reader)
        for r in reader:
            m, k, h, target, mode, labels, i, total = map(int, r)
            key = (m, k, h, target, mode, labels)
            assert i == len(rows[key])
            rows[key].append(total)
    wanted = []
    for m in range(1, 115):
        for k in range(1, 636 * m // 1000 + 1):
            if 3**k < 1 << m:
                continue
            h = (m**m // (k**k * (m - k) ** (m - k))).bit_length() - 1
            if m - h >= 4:
                wanted.append((m, k, h, 9, int(m > 84)))
    assert [r[:-1] for r in rows] == wanted
    # The first empty levels and the three work totals displayed in Section 17.
    empty_levels = [
        21,
        23,
        21,
        40,
        35,
        27,
        62,
        80,
        65,
        8,
        8,
        8,
        10,
        8,
        45,
        29,
        24,
        16,
        34,
        27,
        40,
        37,
        32,
        23,
    ]
    assert [v.index(0) for v in rows.values()] == empty_levels
    totals = {key[0]: sum(v) for key, v in rows.items()}
    assert [totals[m] for m in (60, 82, 85)] == [637, 420_284_511, 255]
    for key, counts in rows.items():
        m, k, h, target, mode, labels = key
        assert len(counts) == m + 1 and counts[0] <= 1 and counts[-1] == 0
        assert all(0 <= v <= 2 * u for u, v in pairwise(counts))
        if m in (60, 85):
            assert literal(*key[:-1]) == (labels, counts)
    print(
        f"All {len(rows)} exclusion profiles end at zero. Independent recursions matched at 60 and 85."
    )
    if not binaries:
        return
    positives = Counter()
    for m, k in ((9, 6), (11, 7), (12, 8), (14, 9), (17, 11), (19, 12)):
        for mode in (0, 1):
            args = m, k, m - 6, 2, mode
            result = check_output(
                [ROOT / "build" / "entropy_sieve", *map(str, args)], text=True
            )
            observed = [tuple(map(int, r)) for r in csv.reader(result.splitlines())]
            labels, counts = literal(*args)
            assert observed == [(*args, labels, i, v) for i, v in enumerate(counts)]
            real = direct(*args)
            assert all(a <= b for a, b in zip(real, counts))
            positives[mode] += real[-1]
    assert positives[0] and positives[1]
    print(
        "Both sieve modes matched literal enumeration and retained true solutions on small cases."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Checks require assertions")
    check(args.binaries)
