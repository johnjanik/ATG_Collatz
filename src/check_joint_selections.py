"""Independent finite checks and rational rate bounds for joint selections."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb

from check_shared import PL, PU, entropy, logs
from joint_selections import DATA, FIELDS, parse, scan, tabulate

BETA = F(".933472")
SIGMA = F(".79193428")


def rates():
    # Entropy support planes at two fixed rational slopes.
    l, u = F(".328596"), F(".873873")
    a, b = -logs(1 - l)[0], -logs(1 - u)[0]
    v, w = logs((1 - l) / l)[1], logs((1 - u) / u)[1]
    # Upper bound for a t + b (2-t) + v p(t-d) + w(k-p(t-d)).
    s = F(".279")
    A = a - b + (v - w) * PU
    D = b * 2 + w * (4 * PL - F("1.4"))
    C = (v - w) * PL
    assert v > 0 > w and 0 < A < F(".000001")
    assert s * (D + 2 * A) + F(".74") * max(0, (1 - s) * BETA - s * C) < F(".791263")
    assert D + 2 * A < F("2.836067") and C > F("2.412304")
    assert (
        s * F("2.836067") + F(".74") * max(0, (1 - s) * BETA - s * F("2.412304"))
        < F(".791264")
        < SIGMA
    )
    c_lo = F(3, 2) * logs(3)[0]
    c_hi = F(3, 2) * logs(3)[1]
    c0 = 2 - F(3, 4) * c_lo
    Dmax = 2 * entropy(2 * PL - F(".7"), 0)
    assert Dmax < F("1.977861")
    assert entropy(2 * PU - F(".5"), 1) > SIGMA
    for x, low, high in [
        (".05", ".29477", ".76137"),
        (".10", ".33188", ".80019"),
        (".15", ".36900", ".83900"),
        (".20", ".40612", ".87781"),
        (".25", ".44323", ".91663"),
        (".279", ".46476", ".93914"),
    ]:
        r = F(x)
        minimum = r + (1 - r) * (F(".25") + (4 * PL - F("2.4")) ** 2 / 2)
        maximum = 1 - (SIGMA - r * Dmax - c0 * F(".61") * (1 - r)) / c_hi
        assert minimum > F(low) and maximum < F(high)
    assert F(".125") * entropy(F(".016"), 0) + F(".002") * logs(3)[1] < F(".017964")
    assert F(".95") * BETA * F(".75") + F(".017964") < F(".683063")
    assert SIGMA - F(".05") * Dmax > F(".693041")
    assert SIGMA - F(".279") * Dmax > F(".240110")
    assert F(".933472") * F(".73") < F(".682")
    tau = F(".6309297")
    cross = -PL * logs(tau)[0] - (1 - PL) * logs(1 - tau)[0]
    assert cross < F(".949956")
    assert (4 * cross - 1 + (3 * F(".000788729") + F(".000005324")) / 4) / 3 < BETA
    assert entropy(PL, 0) < F(".949956")
    # Relaxed constant-weight model, joint table and selection cost.
    for x in (".05", ".25", ".279"):
        r = F(x)
        t = 2 * (PL + PU) / 2 - F(".7")
        q = [(1 - t) ** 2, t * (1 - t), t * (1 - t), t**2]
        J = [
            [r * a * (i == j) + (1 - r) * a * b for j, b in enumerate(q)]
            for i, a in enumerate(q)
        ]
        mutual = sum(
            J[i][j] * logs(J[i][j] / (a * b))[0]
            for i, a in enumerate(q)
            for j, b in enumerate(q)
        )
        G = (
            2 * r * entropy(t, 0)
            - entropy(r, 1)
            + sum(J[i][i] * entropy(r * a / J[i][i], 0) for i, a in enumerate(q))
        )
        assert abs(mutual - G) < F("1e-11")
    print("Entropy planes, thresholds and type-cost identity passed")


def brute(m):
    """All shell inputs, including every rejected one, by direct iteration."""
    groups = defaultdict(list)
    N = H = 0
    Q = 1 << m
    for n in range(Q, 2 * Q):
        x = n
        counts = [0]
        states = [n]
        for j in range(1, 4 * m + 1):
            bit = x % 2
            x = (x * (1 + 2 * bit) + bit) // 2
            counts.append(counts[-1] + bit)
            states.append(x)
            if j <= 2 * m and 3 ** counts[j] < 2**j:
                break
        if len(states) != 4 * m + 1 or 5 * counts[2 * m] >= 7 * m:
            continue
        N += 1
        if 3 ** (5 * (counts[-1] - counts[2 * m]) + 7 * m) < 2 ** (20 * m):
            continue
        if any(
            3 ** (50 * counts[i]) < 2 ** (50 * i - 37 * m)
            for i in range(2 * m, 4 * m + 1)
        ):
            continue
        H += 1
        # Use genuine states modulo 4, independent of the scanner's parity planes.
        letters = tuple(y % 4 for y in states[2 * m : -1 : 2])
        for e in range(3):
            label = tuple(
                (counts[i], states[i] % (6**e)) for i in (0, 2 * m, 3 * m, 4 * m)
            )
            groups[e, label].append((letters, x))
    return N, H, groups


def small():
    shells = range(10, 23, 2)
    raw = scan(shells)
    summary, counts = parse(raw)
    for m in shells:
        N, H, groups = brute(m)
        for e in range(3):
            cells = [cell for (i, _), cell in groups.items() if i == e]
            sizes = list(map(len, cells))
            assert summary[m, e] == [
                N,
                H,
                len(cells),
                sum(s > 1 for s in sizes),
                max(sizes),
            ]
            K = Counter()
            for cell in cells:
                for (x, z), (y, w) in combinations(cell, 2):
                    A = [t for t in range(m) if x[t] == y[t]]
                    K[len(A), m, m, z == w] += 1
                    for U in combinations(A, (m + 19) // 20):
                        K[len(A), U[0], U[1] if len(U) == 2 else m, z == w] += 1
            for c in range(m + 1):
                for i in range(m + 1):
                    for j in range(i, m + 1):
                        assert counts[m, e, i, j].get(c, (0, 0)) == (
                            K[c, i, j, False],
                            K[c, i, j, True],
                        )
        # Direct cell squares with a terminal subtraction, enumerating
        # specific unions (not using the count of matching letters).
        for U in [(), (0,), (0, m // 2), (1, 2, m - 1), tuple(range(5))]:
            for e in range(3):
                total = 0
                for (i, label), cell in groups.items():
                    if i != e:
                        continue
                    proj = Counter(tuple(row[j] for j in U) for row, z in cell)
                    end = Counter((tuple(row[j] for j in U), z) for row, z in cell)
                    total += sum(a * a for a in proj.values()) - sum(
                        a * a for a in end.values()
                    )
                alt = sum(
                    all(x[j] == y[j] for j in U) and z != w
                    for (i, _), cell in groups.items()
                    if i == e
                    for (x, z), (y, w) in combinations(cell, 2)
                )
                assert total == 2 * alt
    print("Direct shell checks and terminal subtraction passed through m=22")
    return raw


def read(name):
    with (DATA / f"joint_selections_{name}.csv").open() as f:
        reader = csv.reader(f)
        assert next(reader) == FIELDS[name].split()
        return [tuple(int(x) if x else "" for x in row) for row in reader]


def tables(raw):
    data = {k: read(k) for k in FIELDS}
    for name, rows in tabulate(raw).items():
        assert rows == [r for r in data[name] if r[0] <= 22]
    with (DATA / "four_block_shells.csv").open() as f:
        old = {int(r["m"]): int(r["low2"]) for r in csv.DictReader(f)}
    with (DATA / "conditional_h_shells.csv").open() as f:
        prev = {
            int(r["m"]): (int(r["H"]), int(r["distinct_terminal_pairs"]))
            for r in csv.DictReader(f)
        }
    for m, e, N, H, labels, repeat, largest, d, z in data["shells"]:
        assert N == old[m]
        if e == 1 and m in prev:
            assert prev[m] == (H, d)
        key = m, e
        hist = {c: (v, w) for i, j, c, v, w in data["hist"] if (i, j) == key}
        assert (
            sum(v for v, w in hist.values()) == d
            and sum(w for v, w in hist.values()) == z
        )
        assert len(hist) == m + 1 and 0 < largest <= H and repeat <= labels <= H
        bases = [r for r in data["bases"] if r[:2] == key]
        b = (m + 19) // 20
        assert len(bases) == comb(m, b)
        assert [tuple(t for t in a[2:4] if t != "") for a in bases] == list(
            combinations(range(m), b)
        )
        for i, j, r, n, h, k in data["unions"]:
            if (i, j) != key:
                continue
            assert n == comb(m, r)
            assert h == sum(comb(c, r) * v for c, (v, w) in hist.items())
            assert k == sum(comb(c, r) * w for c, (v, w) in hist.items())
            if r in range(b, 5 * b + 1, b):
                assert sum(a[3 + r // b] for a in bases) == comb(r, b) * h
        if key == (34, 1):
            assert (H, d, z) == (2608705, 198780326, 98)
            assert max(bases, key=lambda a: a[-1])[2:4] == (0, 17)
            assert min(bases, key=lambda a: a[-1])[2:4] == (12, 18)
    print("Complete tables, extension identities and cross-checks passed")


def sampling():
    # Likelihood-ratio test in the smooth projection lemma, including zero
    # probabilities. The average product over the support is at most one.
    words = [(i % 4, (i // 3) % 4, (i * i) % 4, i % 2, (i // 5) % 4) for i in range(19)]
    assert len(set(words)) == len(words)
    for k in range(6):
        for U in combinations(range(5), k):
            ratio = F(0)
            for x in words:
                v = F(sum(all(y[i] == x[i] for i in U) for y in words), len(words))
                for i in U:
                    v *= F(
                        sum(y[:i] == x[:i] for y in words),
                        sum(y[: i + 1] == x[: i + 1] for y in words),
                    )
                ratio += v
            assert ratio <= len(words)
    print("Projection likelihood ratios passed for all subsets of the test code")


if __name__ == "__main__":
    rates()
    sampling()
    tables(small())
