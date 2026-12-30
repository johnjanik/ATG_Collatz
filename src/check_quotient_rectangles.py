"""Exact constants, independent suffix reconstruction, and rectangle checks."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

from check_shared import PL, PU, entropy, logs
from conditional_h import passing
from quotient_rectangles import COUNTS, DATA, SHELLS, SIDES, parse, scan


def constants():
    sigma, beta = Q(".79193428"), Q(".933472")
    tau = Q(".6309297")
    slope = logs(tau / (1 - tau))[0]
    h_star = -logs(1 - tau)[0] - PL * slope
    assert 4 * h_star - 1 + (3 * Q(".000788729") + Q(".000005324")) / 4 < 3 * beta
    assert h_star < Q(".949956") and PL * slope > Q(".48807")
    rise = Q(".07") * Q(".949956") + Q(".93") * beta - Q(".293") * Q(".48807")
    minimum = sigma - Q(".0001")
    assert rise < Q(".791622") < minimum
    entropy_cap = Q("1.977861")
    assert (
        3 * sigma
        - Q(".15") * entropy_cap
        - Q("1.38")
        - Q(".603")
        - 8 * Q(".005")
        - 2 * Q(".025")
    ) > Q(".0061")
    assert Q(".005") + Q(".025") < Q(".397")
    assert Q(".69") - Q(".293") == Q(".397")
    assert minimum - Q(".10") - Q(".69") - 4 * Q(".0002") - Q(".0005") > Q(".00053")
    assert Q(".397") + Q(".0002") < Q(".3975")
    assert Q(".74") * beta == Q(".69076928") < Q(".691")
    assert sigma - Q(".05") * entropy_cap > Q(".69304")
    assert Q(".691") + Q(".1") < sigma
    # The two atom bounds in Theorem 11, with all quadratic coefficients.
    terminal = Q(".74") * beta
    early = Q(".69") + Q(".3975") - Q(".397")
    assert early < terminal
    margin = minimum - Q(".1") - terminal - 15 * Q(".00003")
    assert margin == Q(".000615") > Q(".0006")
    # The construction with an omitted early orbit.
    assert Q(".69") * entropy(PU, 1) + Q(".307") * entropy(
        Q(".2785") / Q(".307"), 1
    ) + Q(".003") > Q(".79534")
    assert 2 * Q(".69") * (1 - entropy(PL, 0)) > Q(".069")
    assert Q("1.1245") > 4 * PU - Q("1.4")
    assert Q("1.1245") * logs(3)[0] - 2 > -Q(".22")
    assert Q(".69") + logs(3)[0] * Q(".2785") - (1 - logs(3)[0] / 2) * Q("1.693") > Q(
        ".77"
    )
    print("Four-block, relation, selection and merger margins passed")


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def history(m, n):
    assert 2**m <= n < 2 ** (m + 1)
    x = n
    d = 69 * m // 100
    v = 0
    states = [n]
    for i in range(1, 2 * m + 1):
        p = x % 2
        v += p
        assert 3**v >= 2**i
        x = (x if not p else 3 * x + 1) // 2
        states.append(x)
    assert v * 5 < 7 * m
    y = x
    bits = []
    w = 0
    for i in range(1, 2 * m + 1):
        p = x % 2
        w += p
        bits.append(p)
        assert 3 ** (50 * (w + v)) >= 2 ** (50 * (2 * m + i) - 37 * m)
        x = (x if not p else 3 * x + 1) // 2
    assert 3 ** (5 * w + 7 * m) >= 2 ** (20 * m)
    symbols = bytes(a + 2 * b for a, b in zip(bits[::2], bits[1::2]))
    q = tuple(symbols.count(z) for z in range(4))
    X = states[2 * m - d]
    a = sum(t % 2 for t in states[2 * m - d : -1])
    return (v, q), X, y, a, x, symbols


def signature(x, y):
    joint = Counter(zip(x, y))
    return tuple(joint[i, j] for i, j in product(range(4), repeat=2))


def compare(block, m, result, examples):
    # One orientation of each pair of unordered sides, multiplied by eight.
    b = (m + 19) // 20
    for (i, j, a, other_end, u, v, positions, res), (
        k,
        l,
        c,
        d,
        w,
        z,
        other,
        res2,
    ) in combinations(block, 2):
        if len({i, j, k, l}) < 4:
            continue
        result["disjoint"] += 8
        if a == c or a == d or other_end == c or other_end == d:
            continue
        result["ends"] += 8
        common = sum(u[t] == w[t] for t in positions & other)
        result["max_common"] = max(result["max_common"], common)
        weight = 8 * comb(common, b)
        if not weight:
            continue
        result["live"] += 8
        result["tickets"] += weight
        if a != other_end and c != d:
            result["different"] += weight
        if res == res2 and res is not None:
            result["mod6"] += weight
        matches = [sum(p == q for p, q in zip(x, y)) for x in (u, v) for y in (w, z)]
        if len(set(matches)) != 1:
            continue
        result["trace"] += weight
        if len(examples) < 4:
            examples.append((i, j, k, l, matches[0], common))
        if (
            len(
                {
                    sum((p % 2) == (q % 2) for p, q in zip(x, y))
                    for x in (u, v)
                    for y in (w, z)
                }
            )
            != 1
        ):
            continue
        result["binary"] += weight
        result["middle_merge"] += weight * (u == v or w == z)
        if len({signature(x, y) for x in (u, v) for y in (w, z)}) == 1:
            result["full"] += weight
            result["grids"] += 8


def rebuild(m, pairs, saved):
    groups = defaultdict(list)
    d = 69 * m // 100
    result = Counter()
    examples = []
    for i, j in pairs:
        assert i < j
        key, X, Y, a, Z, u = history(m, i)
        key2, X2, Y2, a2, Z2, v = history(m, j)
        assert key == key2 and a == a2
        assert (Y == Y2) == (u == v)
        # Test the entire common suffix by the integer entrance residue.
        shift, rem = divmod(X2 - X, 2**d)
        assert not rem and Y2 - Y == 3**a * shift
        result["sides"] += 2
        result["merged"] += 2 * (Z == Z2)
        pos = {s for s in range(m) if u[s] == v[s]}
        res = i % 6, Y % 6, Z % 6
        if res != (j % 6, Y2 % 6, Z2 % 6):
            res = None
        groups[key].append((i, j, Z, Z2, u, v, pos, res))
    for block in groups.values():
        compare(block, m, result, examples)
    for name in list(saved)[4:]:
        assert saved[name] == result[name], (m, name, saved[name], result[name])
    assert result["middle_merge"] == {35: 48, 36: 56}.get(m, 0)
    if examples:
        print(f"m={m}, trace example (four starts, matches, common): {examples[0]}")


def small(census, sides):
    header, counts, starts = parse(scan(range(10, 23)))
    assert starts == sorted((m, x, y) for m in range(10, 23) for x, y in sides[m])
    for r in counts:
        assert dict(zip(header, r)) == census[r[:2]]
    # A different shell enumerator and direct address test, also at lengths
    # well below the target, where small shells have nonempty comparisons.
    for m in range(10, 21):
        H = list(passing(m))
        assert len(H) == census[m, m]["H"]
        for d in {max(0, 9 * m // 10 - 12), 69 * m // 100}:
            by = defaultdict(list)
            for n, weight, y, _, _, _, z, word in H:
                digits = tuple(word >> (2 * i) & 3 for i in range(m))
                q = tuple(digits.count(j) for j in range(4))
                x = n
                for _ in range(2 * m - d):
                    x = (3 * x + 1 if x % 2 else x) // 2
                by[weight, q, x % 2**d].append(n)
            actual = sorted(
                tuple(sorted(pair))
                for group in by.values()
                for pair in combinations(group, 2)
            )
            assert 2 * len(actual) == census[m, d]["sides"]
            if d == 69 * m // 100:
                assert actual == sides[m]
    print("Independent small shells, entrance addresses and scanner replay passed")


def example():
    indices = (69488684903, 98666118687, 85213526011, 85213526015)
    rows = [history(36, n) for n in indices]
    assert [x[2] for x in rows] == [
        130416374198,
        185176586279,
        159928758343,
        159928758343,
    ]
    assert [x[4] for x in rows] == [1007265314, 1430203478, 1235202956, 1235202956]
    assert rows[1][1] - rows[0][1] == 2**24 * 103041
    u, v, w, z = [row[-1] for row in rows]
    assert [i + 1 for i in range(36) if u[i] == v[i] == w[i] == z[i]] == [2, 5, 18]
    assert [signature(t, w)[1] for t in (u, v)] == [0, 1]
    for x, y in product((u, v), (w, z)):
        assert sum(i == j for i, j in zip(x, y)) == 9
        assert sum(i % 2 == j % 2 for i, j in zip(x, y)) == 18


def check():
    example()
    census = {
        (int(r["m"]), int(r["length"])): {k: int(v) for k, v in r.items()}
        for r in table(COUNTS)
    }
    pairs = defaultdict(list)
    for row in table(SIDES):
        m, i, j = map(int, row.values())
        pairs[m].append((i, j))
    assert set(census) == {
        (m, d) for m in SHELLS for d in range(max(0, 9 * m // 10 - 12), m + 1)
    }
    prior = {
        int(r["m"]): (int(r["N"]), int(r["H"]))
        for r in table(DATA / "joint_selections_shells.csv")
    }
    for (m, d), r in census.items():
        if m in prior:
            assert (r["N"], r["H"]) == prior[m]
        if (m, d + 1) in census:
            assert all(
                v >= census[m, d + 1][name] for name, v in r.items() if name != "length"
            )
        assert r["ends"] <= r["disjoint"] <= r["sides"] ** 2
        assert r["live"] <= r["ends"]
        assert r["grids"] <= r["full"] <= r["binary"] <= r["trace"] <= r["tickets"]
        assert r["tickets"] <= r["live"] * comb(m, (m + 19) // 20)
        assert r["max_common"] <= m
    small(census, pairs)
    for m in SHELLS:
        assert pairs[m] == sorted(set(pairs[m]))
        rebuild(m, pairs[m], census[m, 69 * m // 100])
    print(
        "All saved sides, terminal tests, four-corner weights and simultaneous tables passed"
    )


if __name__ == "__main__":
    constants()
    check()
