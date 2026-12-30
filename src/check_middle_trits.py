"""Rational rate enclosures, direct small shells, and checks of the saved tables."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isclose, log2, prod, sqrt

from check_shared import PL, PU, entropy, logs
from middle_trits import DATA, FIELDS, height, interval, join_tree, parse, scan


def rates():
    # A single supporting line for the selection charge and a 16-state
    # Gibbs bound. All displayed constants here refer to bits per m.
    r, t, x = Q(".05"), Q(".353"), Q("1.25")
    theta = 2 * PL - Q(".7")
    D = Q("1.977861")
    assert PL < 1 / logs(3)[1] <= 1 / logs(3)[0] < PU
    assert 2 * entropy(theta, 0) < D
    z = (t / (t - r)) ** 3
    Z = (1 + x) ** 4 + (z - 1) * (1 + x * x) ** 2
    lower = (4 + 4 * theta * logs(x)[0] - logs(Z)[1]) / 3
    intercept = r * D + t * entropy(r / t, 0) - entropy(r, 1) - t * logs(t / (t - r))[0]
    assert lower - intercept > Q(".00538")
    c = Q(".76137")
    assert r * D + c * entropy(r / c, 0) - entropy(r, 1) + Q(".0053") < Q(".084")
    # ln 2 < .694 by a finite lower bound for exp(.694).
    y = Q(".694")
    assert 1 + y + y**2 / 2 + y**3 / 6 + y**4 / 24 + y**5 / 120 > 2
    assert 4 * (Q(".48") - Q(".3616")) ** 2 > Q(".084") * Q(".96") * y
    assert Q(".04") + Q(".3616") * logs(3)[0] > Q(".613")
    assert 1 + logs(3)[0] * (2 * theta - Q(".45")) - Q("1.55") > Q(".517")
    assert (1 - entropy(PL, 0)) * Q(".17") > Q(".0082")
    assert (1 - entropy(theta, 0)) * 2 / (2 / Q(".83") + Q(".25")) > Q(".0082")
    assert Q(".0082") / 4 == Q(".00205")
    assert Q(".004") - logs(5)[1] / 1024 > Q(".0017")
    assert r * D + c * entropy(r / c, 0) - entropy(r, 1) < Q(".07864")
    assert Q(".99") * Q(".0013") - Q(".01") * Q(".07864") > Q(".00050")
    assert Q(".99") * Q(".0005") - Q(".01") * Q(".005232") > Q(".00043")
    # The common past suffix and the contributions to one table.
    sigma, beta = Q(".79193428"), Q(".933472")
    tau = Q(".6309297")
    slope = logs(tau / (1 - tau))[0]
    h_star = -logs(1 - tau)[0] - PL * slope
    zeta = PL * slope
    assert h_star < Q(".949956") and zeta > Q(".48807")
    cs, c2 = Q(".000788729"), Q(".000005324")
    assert 4 * h_star - 1 + (3 * cs + c2) / 4 < 3 * beta
    assert (Q(".949956") + 3 * beta) / 4 - Q(".30") * zeta < Q(".79118")
    cap = Q(".513410")
    assert beta * Q(".55") < cap
    assert Q(".75") + Q(".0419") < sigma
    suffixes = sigma - cap
    partners = sigma - r * D - (1 - r) * cap
    assert suffixes == Q(".27852428")
    assert partners == Q(".20530173")
    assert suffixes + partners > Q(".4838")
    assert 2 * suffixes - Q(".005232") > Q(".5518")
    density = 2 * sigma - r * D
    assert density - 2 * Q(".74") > Q(".00497")
    assert sigma - r * D - Q(".69") > Q(".003")
    assert density + 2 * Q(".003") > Q("1.49097")
    # The homogeneous type is evaluated near the exact theta. The following
    # bounds use interval endpoints for every factor, including signed logs.
    a, b = theta, 2 * PU - Q(".7")
    qlo = [(1 - b) ** 2, a * (1 - b), a * (1 - b), a * a]
    qhi = [(1 - a) ** 2, b * (1 - a), b * (1 - a), b * b]
    I = [Q(0), Q(0)]
    for i, j in product(range(4), repeat=2):
        lo = (1 - r) * qlo[i] * qlo[j] + (i == j) * r * qlo[i]
        hi = (1 - r) * qhi[i] * qhi[j] + (i == j) * r * qhi[i]
        l = logs(lo / (qhi[i] * qhi[j]))[0]
        u = logs(hi / (qlo[i] * qlo[j]))[1]
        I[0] += min(lo * l, hi * l)
        I[1] += max(lo * u, hi * u)
    loss_lo, loss_hi = 4 - 4 * entropy(a, 0) + I[0], 4 - 4 * entropy(b, 1) + I[1]
    assert Q(".00523189") < I[0] <= I[1] < Q(".00523191")
    assert Q(".0495101") < loss_lo <= loss_hi < Q(".0495103")
    assert loss_lo / 8 - I[1] > Q(".000956")
    assert 2 * I[1] / loss_lo < Q(".21135")
    print("Entropy, coverage, trit and homogeneous rates passed")


def direct():
    # Independent iteration. Test survival, floor and final weight with powers.
    shells = range(10, 15)
    past, counts = parse(scan(shells))
    targets = Counter()
    pooled = {(int(x["m"]), int(x["v"])): x for x in read("pooled")}
    for m in shells:
        Q0 = 2**m
        all_pasts = defaultdict(list)
        for n in range(Q0, 2 * Q0):
            y = n
            v = 0
            for i in range(1, 2 * m + 1):
                v += y % 2
                y = (y if y % 2 == 0 else 3 * y + 1) // 2
                if 3**v < 2**i:
                    break
            else:
                if 5 * v < 7 * m:
                    all_pasts[v].append((n, y))
        assert sorted(all_pasts) == sorted(v for k, v in past if k == m)
        for v, rows in all_pasts.items():
            assert rows == past[m, v]
            lo, hi = interval(m, v)
            assert all(lo <= y < hi for _, y in rows)
            G = Counter(y for _, y in rows)
            F = {}
            groups = defaultdict(list)
            for y in range(lo, hi):
                z, w, symbols = y, 0, []
                for i in range(1, 2 * m + 1):
                    p = z % 2
                    w += p
                    if i % 2:
                        first = p
                    else:
                        symbols.append(first + 2 * p)
                    z = (z if p == 0 else 3 * z + 1) // 2
                    if 3 ** (50 * (v + w)) < 2 ** (50 * (2 * m + i) - 37 * m):
                        break
                else:
                    if 3 ** (5 * w + 7 * m) >= 2 ** (20 * m):
                        F[y] = (symbols, z)
                        groups[tuple(symbols.count(i) for i in range(4))].append(y)
            for a in range(height(hi - lo) + 1):
                s = 3**a
                tab = Counter((y - lo) % s for y in F)
                for y in G:
                    r = (y - lo) % s
                    assert counts[m, v][a, r] == tab[r]

            # Count pooled candidate pairs by sums of squares, including zero-hit tables.
            def agree(same_end, j, group=F):
                keys = Counter(
                    (
                        tuple(x.count(i) for i in range(4)),
                        z if same_end else 0,
                        x[j] if j is not None else 0,
                    )
                    for x, z in group.values()
                )
                return sum(k * k for k in keys.values())

            if m <= 12:
                assert agree(False, None) - agree(True, None) == int(
                    pooled[m, v]["F_pairs"]
                )
                assert sum(agree(False, j) - agree(True, j) for j in range(m)) == int(
                    pooled[m, v]["F_hits"]
                )
            # Reconstruct full ordered joint tables without bit masks.
            for group in groups.values():
                if sum(y in G for y in group) < 2:
                    continue
                pairs = Counter()
                exact = Counter()
                for y, u in product(group, repeat=2):
                    x, z = F[y]
                    w, t = F[u]
                    if z == t:
                        continue
                    joint = [0] * 16
                    for b, c in zip(x, w):
                        joint[4 * b + c] += 1
                    key = ".".join(map(str, joint))
                    pairs[key] += 1
                    exact[key] += G[y] * G[u]
                for key in exact:
                    if exact[key]:
                        targets[m, v, key] = (pairs[key], exact[key])
    assert targets == {
        (int(x["m"]), int(x["v"]), x["table"]): (int(x["F_pairs"]), int(x["H_pairs"]))
        for x in read("pairs")
        if int(x["m"]) in shells
    }
    print("All candidate trit counts and exact ordered pair tables through m=14 passed")


def read(name):
    with (DATA / f"middle_trits_{name}.csv").open() as f:
        rows = csv.DictReader(f)
        assert rows.fieldnames == FIELDS[name].split()
        return list(rows)


def near(x, y):
    assert isclose(float(x), float(y), rel_tol=1e-10, abs_tol=3e-8), (x, y)


def saved():
    with (DATA / "four_block_shells.csv").open() as f:
        known = {
            int(x["m"]): (int(x["low2"]), int(x["low_heavy"]))
            for x in csv.DictReader(f)
        }
    with (DATA / "joint_selections_shells.csv").open() as f:
        H = {int(x["m"]): int(x["H"]) for x in csv.DictReader(f)}
    strata = defaultdict(list)
    for row in read("levels"):
        m, v = int(row["m"]), int(row["v"])
        assert 3 ** int(row["depth"]) == int(row["modulus"])
        assert float(row["net"]) <= float(row["corrected"]) + 1e-9
        assert float(row["corrected"]) <= float(row["log_R"]) + 1e-9
        assert float(row["smooth"]) >= float(row["exposure"]) - 1e-8
        strata[m, v].append(row)
    for (m, v), rows in strata.items():
        root = rows[0]
        lo, hi = interval(m, v)
        assert int(root["width"]) == hi - lo
        assert len(rows) == height(hi - lo) + 1
        baseline = int(root["S"]) * int(root["F"]) / (hi - lo)
        near(root["smooth"], baseline)
        n = int(root["H"])
        near(rows[-1]["smooth"], n)
        if n:
            near(sum(float(row["net"]) for row in rows), log2(n / baseline))
    shells = read("shells")
    assert [int(row["m"]) for row in shells] == list(range(10, 25))
    for row in shells:
        m, n = int(row["m"]), int(row["H"])
        assert int(row["S"]) == known[m][0] and n <= known[m][1]
        if m in H:
            assert n == H[m]
        parts = [v for (k, _), v in strata.items() if k == m]
        assert sum(int(part[0]["H"]) for part in parts) == n
        near(sum(float(part[0]["smooth"]) for part in parts), row["smooth"])
        near(log2(n / float(row["smooth"])), row["gain"])
        for label in ["log_R", "corrected"]:
            near(
                sum(float(s[label]) * int(s["H"]) for part in parts for s in part) / n,
                row[label],
            )
    for row in read("pairs"):
        tab = list(map(int, row["table"].split(".")))
        assert len(tab) == 16 and sum(tab) == int(row["m"])
        assert [sum(tab[i : i + 4]) for i in range(0, 16, 4)] == [
            sum(tab[i::4]) for i in range(4)
        ]
        assert sum(tab[::5]) == int(row["matches"])
        w = int(row["S"]) ** 2 * int(row["F_pairs"]) / int(row["width"]) ** 2
        near(w, row["smooth"])
        near(log2(int(row["H_pairs"]) / w), row["net"])
        assert float(row["net"]) <= float(row["corrected"]) + 1e-9
        assert float(row["corrected"]) <= float(row["log_R"]) + 1e-9
    live = read("pairs")
    for row in read("pooled"):
        m, v = int(row["m"]), int(row["v"])
        rows = [x for x in live if (int(x["m"]), int(x["v"])) == (m, v)]
        assert sum(int(x["H_pairs"]) for x in rows) == int(row["H_pairs"])
        assert sum(int(x["H_pairs"]) * int(x["matches"]) for x in rows) == int(
            row["H_hits"]
        )
        assert int(row["F"]) == int(strata[m, v][0]["F"])
        assert int(row["H"]) == int(strata[m, v][0]["H"])
        for kind in ["pairs", "hits"]:
            near(
                (int(row["S"]) / int(row["width"])) ** 2 * int(row["F_" + kind]),
                row["smooth_" + kind],
            )
        assert int(row["F_hits"]) <= m * int(row["F_pairs"])
    print("Saved populations, signed changes and entropy corrections passed")


def suffix_counts():
    # Reconstruct each past suffix by its entrance residue, and enumerate the
    # selected positions directly instead of packing them into bit masks.
    rows, _ = parse(scan())
    saved_rows = {(int(r["m"]), int(r["v"])): r for r in read("suffixes")}
    assert rows.keys() == saved_rows.keys()
    for (m, v), past in rows.items():
        d, b = 37 * m // 50, (m + 19) // 20
        floor = [
            next(
                i
                for i in range(4 * m + 1)
                if 3 ** (50 * i) >= 2 ** (50 * (2 * m + j) - 37 * m)
            )
            for j in range(1, 2 * m + 1)
        ]
        groups = defaultdict(list)
        suffix = Counter()
        for n, y in past:
            z = y
            symbols = []
            weight = a = 0
            for j, minimum in enumerate(floor):
                bit = z % 2
                weight += bit
                if v + weight < minimum:
                    break
                if j % 2:
                    symbols.append(a + 2 * bit)
                else:
                    a = bit
                z = (z if not bit else 3 * z + 1) // 2
            else:
                if 3 ** (5 * weight + 7 * m) < 2 ** (20 * m):
                    continue
                states = [n]
                for _ in range(2 * m):
                    x = states[-1]
                    states.append((3 * x + 1 if x % 2 else x) // 2)
                assert states[-1] == y
                suffix[states[2 * m - d] % 2**d] += 1
                q = tuple(symbols.count(j) for j in range(4))
                groups[q].append((states, symbols, z))

        pairs = selected = tables = cells = peak = 0
        longest = disjoint = -1
        for members in groups.values():
            by_table = defaultdict(list)
            for (x, s, z), (y, t, u) in product(members, repeat=2):
                if z == u:
                    continue
                pairs += 1
                match = [i for i in range(m) if s[i] == t[i]]
                if len(match) < b:
                    continue
                joint = [0] * 16
                for first, second in zip(s, t):
                    joint[4 * first + second] += 1
                by_table[tuple(joint)].append((x, y, match))
                selected += comb(len(match), b)
            tables += len(by_table)
            for block in by_table.values():
                if len(block) == 1:
                    cells += comb(len(block[0][-1]), b)
                    peak = max(peak, 1)
                    continue
                hits = Counter(
                    q for _, _, match in block for q in combinations(match, b)
                )
                cells += len(hits)
                peak = max(peak, max(hits.values()))
                for (x, y, i), (xx, yy, j) in combinations(block, 2):
                    if len(set(i).intersection(j)) < b:
                        continue
                    run = 0
                    for k in range(1, 2 * m + 1):
                        idx = 2 * m - k
                        if (x[idx] - xx[idx]) % 2**k or (y[idx] - yy[idx]) % 2**k:
                            break
                        run = k
                    longest = max(longest, run)
                    if len({x[0], y[0], xx[0], yy[0]}) == 4:
                        disjoint = max(disjoint, run)
        # Below d every selected pair has a different ordered suffix key.
        assert longest < d
        assert tuple(map(int, saved_rows[m, v].values())) == (
            m,
            v,
            d,
            b,
            sum(suffix.values()),
            len(suffix),
            max(suffix.values(), default=0),
            pairs,
            selected,
            selected,
            tables,
            cells,
            peak,
            longest,
            disjoint,
        )
    assert sum(int(r["selected"]) for r in saved_rows.values()) == 10210330
    print(
        "Suffixes, tables and common selections checked by entrance residues through m=24"
    )


def small_trees():
    # Non-power-of-three size, empty branches, repeated pasts and both dimensions.
    for width in range(2, 19):
        past = [i for i in range(width) if i % 3] + [1, 1]
        for dim in (1, 2):
            candidates = [
                x for x in product(range(width), repeat=dim) if sum(x) % 5 != 3
            ]
            f = [
                Counter(tuple(i % (3**a) for i in x) for x in candidates)
                for a in range(height(width) + 1)
            ]
            layers, paths = join_tree(width, past, f)
            g = Counter(past)
            count = sum(prod(g[i] for i in x) for x in candidates)
            assert count == len(paths)
            near(layers[0][0], len(past) ** dim * len(candidates) / width**dim)
            for a, layer in enumerate(layers):
                s = 3**a
                sizes = Counter(i % s for i in range(width))
                smooth = sum(
                    f[a][tuple(i % s for i in x)] / prod(sizes[i % s] for i in x)
                    for x in product(past, repeat=dim)
                )
                near(smooth, layer[0])
            assert (
                sum(2 ** (-x / 2) for x in paths) <= sqrt(count * layers[0][0]) + 1e-9
            )
    print("Unbalanced trees, multiplicities and inverse moments passed")


if __name__ == "__main__":
    rates()
    small_trees()
    direct()
    saved()
    suffix_counts()
