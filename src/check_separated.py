"""Independent digit, conditional prediction, census and counting checks."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb

from check_carry_windows import graph
from check_divisor_lists import literal_tables
from check_increments import read
from check_shared import DL, DU, PL, PU, entropy, logs


def rates():
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    gap = (1-DL)*10**6
    assert gap*PU < 31576 and (gap*(1-PL)+520)/2 < 9500
    budget = 724-5*F("125.15")-F("14.9705")-F("42.5")
    assert budget == F("40.7795")
    sigma = F("125.15")-budget

    def choose(n, x):
        return n*entropy(x/n, 0) if x else 0

    for e, s, delta in (("0", "2.72", ".127"), (".25", "2", "1.239"),
                        (".5", "1.5", ".550"), ("1", ".5", "1.039"),
                        ("1.25", ".1", ".806"), ("1.35", "0", ".036")):
        e, s = F(e), F(s)
        used = choose(31576, e)+choose(9500+e, e)+choose(31576, s)
        assert used+F(delta) < budget

    rate = F(19)*F(".15")+F(19, 18)
    assert (rate*budget-F(19, 18)*sigma-F("12.56"))/F("2.75") > F("20.96")
    assert (rate+F(19, 18))/F("2.75") == F(893, 495)
    assert 2*F(".4")**2/31576 > F(".00001")
    assert 2*F(".5")**2/31576 > F(".0000158")
    q = 1-PU
    assert logs(1+q)[0] > F(".45319")
    assert logs((1+q)/(1+q/16))[0] > F(".42029")
    assert -logs(2*(1-PL))[1] > F(".43803")
    assert q < 1-PL < F(1, 2)
    for cap, exact, soft in ((200, 628, 677), (1000, 2393, 2581),
                             (gap, 110614, 119273), (2*gap+2, 221045, 238349)):
        assert max(0, cap)+sigma < F(".45319")*exact
        assert max(0, cap)+sigma < F(".42029")*soft
    assert gap+2+sigma-budget < 110528*F(".45319")
    print("Verified six decoding rates and the fixed-offset thresholds.")


def trit_tables():
    """Certify the two carry inequalities by counting ordered index pairs."""
    cells = list(product(range(3), repeat=2))
    carry = {x: (x[1]-x[0]) % 3 for x in cells}
    pairs = list(combinations_with_replacement(cells, 2))
    for x, y in product(pairs, repeat=2):
        if carry[x[0]] == carry[x[1]] or carry[y[0]] == carry[y[1]]:
            continue
        if all(a == c or b == d for (a, b), (c, d) in product(x, y)):
            assert any(len({t[k] for t in x+y}) == 1 for k in range(2))

    # Given indices used by the first two tests, compare the two unused
    # carries on that side. Repeated cells still have distinct indices.
    samples = list(combinations_with_replacement(cells, 4))
    remain = {x: {(i, j) for i, j in permutations(range(4), 2)
                  if len({carry[x[t]] for t in range(4) if t != i and t != j}) == 2}
              for x in samples}
    checked = tight = 0
    for x, y in product(samples, repeat=2):
        checked += 1
        if not remain[x] or not remain[y]:
            continue
        b, l, n = [], [], []
        for i, (o, d) in enumerate(x):
            for j, (v, e) in enumerate(y):
                if o != v:
                    (n if d != e else l).append((i, j))
                elif d != e:
                    b.append((i, j))
        left = sum((i, k) in remain[x] and (j, t) in remain[y]
                   for i, j in b for k, t in l)
        right = sum(i != k and j != t for i, j in n for k, t in b+l)
        assert left <= 2*right
        tight += 0 < left == 2*right
    assert checked == 495**2 and tight
    print(f"Verified {checked:,} pairs of trit multisets, {tight} positive equalities.")


def delays():
    # Change one half, leaving subsequent zero counts fixed. Recompute
    # every ternary digit up to the predicted first carry difference.
    checks = 0
    for h in range(5):
        for unit, diff, z, base in product((1, -1, 2, -5), (1, 2, 4, 5),
                                           product(range(3), repeat=h), (0, 1)):
            jump = 2*3**h*diff
            pos = 20+jump-base
            delta = 0
            for j, step in enumerate((0,)+z):
                if j:
                    pos -= 1+step
                delta += 3**j*((1 << pos)-(1 << (pos-jump)))
            mod = 3**(h+2)
            value = delta*pow(unit, -1, mod) % mod
            assert value in (mod//3, 2*mod//3)
            checks += 1
    print(f"Verified {checks:,} delayed differences at five carry depths.")


def orbit_tests():
    # For a prescribed input offset test every prediction vector at length 7.
    # Group the leaves by weight, waiting-time parity and the number of starts.
    n = 7
    p, q = F(63, 100), F(37, 100)
    words = []
    for x in range(1 << n):
        a = []
        for i in range(n):
            if x & 1:
                a.append(i)
                x = (3*x+1)//2
            else:
                x //= 2
        words.append(a)
    count = checks = 0
    for offset in range(1 << n):
        hist = Counter()
        for x, a in enumerate(words):
            b = words[(x+offset) % len(words)]
            if len(a) != len(b):
                continue
            count += 1
            moved = odd = starts = 0
            end = -1
            for i, (s, t) in enumerate(zip(a, b)):
                if s != t:
                    starts += min(s, t) > end
                    moved |= 1 << i
                    odd |= ((s-t) & 1) << i
                end = max(s, t)
            hist[len(a), moved, odd, starts] += 1
        for eps in (F(0), F(1, 16)):
            normal = (1+q)/(1+q*eps)
            totals = defaultdict(F)
            for (k, moved, odd, starts), freq in hist.items():
                wt = freq*p**k*q**(n-k)*normal**moved.bit_count()/(2*q)**starts
                for target in range(1 << k):
                    loss = ((target ^ odd) & moved).bit_count()
                    totals[k, target] += wt*eps**loss
            assert all(v <= 1 for v in totals.values())
            checks += len(totals)
    assert count == comb(2*n, n)
    print(f"Verified {checks:,} offset/weight/prediction tests at {count:,} orbit pairs.")


def odd(w):
    return [j for j in range(w.bit_length()-1, -1, -1) if w >> j & 1]


def shifted(x, y, v, k, value):
    a, b = odd(x), odd(y)
    terms = [v*((1 << i)-(1 << j)) for i, j in zip(b, a)]
    terms += [0]*(k-len(terms))
    path = []
    carry = 0
    for delta in terms:
        digit = value % 3
        assert digit == (carry+delta) % 3
        path.append((delta % 3, digit))
        carry = (carry+delta-digit)//3
        value //= 3
    return path


def categories(x, y):
    # C for carry only, L for cancellation, N for both sign and digit differ.
    return "".join(("Q" if a == b else "C") if u == v else ("L" if a == b else "N")
                   for (u, a), (v, b) in zip(x, y))


def census():
    records = list(read("separated_census"))
    old = {t[0]: t for t in read("carry_triples")}
    assert [t[0] for t in records] == list(range(8, 35))
    for m, k, h, r, size, bins, distinct, complete, count_bins, same in records:
        assert 3**(k-1) < 2**m < 3**k
        den = k**k*(m-k)**(m-k)
        assert 2**h*den <= m**m < 2**(h+1)*den
        v = (3**k+k*3**(k-1)//2**m)//2**h
        assert 3**r <= 2*v+1 < 3**(r+1)
        dp = Counter({0: 1})
        for t in range(1, m+1):
            dp = Counter({i: dp[i]+dp[i-1] for i in range(k+1) if 3**i >= 2**t})
        assert size == dp[k] and bins <= size
        if m in old:
            assert old[m][4:6] == (size, bins) and old[m][8] == distinct
        if m < 34:
            assert complete == count_bins == same == 0
    assert records[-1][4:] == (39993895, 39340788, 17252, 16, 16, 895)
    m, k, h, r = records[-1][:4]
    a, d = 2**(m+h), 3**k
    inv = pow(a, -1, d)
    offsets = set()
    samples = list(read("separated_offsets"))
    assert len(set(samples)) == len(samples) == 895
    passed, hist, times = set(), Counter(), Counter()
    for n, z, p, x, y, nu, g, f, carry, cancel, mix, moved, quiet in samples:
        assert n == m and (g, f) == (22, 1)
        links = []
        for w, t in zip((p, x, y), (nu, nu+g, nu+f)):
            assert w < 2**m and w.bit_count() == k
            link = count = 0
            for j in range(m):
                bit = (w >> j) & 1
                count += bit
                assert 3**count >= 2**(j+1)
                link = 3**bit*link+(bit << j)
            assert divmod(link*inv % d, 3**r) == (z, t)
            links.append(link)
        offsets.add((links[1]-links[0], links[2]-links[0]))
        t = categories(shifted(p, x, 1, k, a*g), shifted(p, y, 1, k, a*f))
        assert (carry, cancel, mix) == tuple(t.count(ch) for ch in "CLN")
        assert (moved, quiet) == tuple(sum(b != c and kind == ch
                                          for b, c, kind in zip(odd(x), odd(y), t))
                                      for ch in "CQ")
        hist[mix] += 1
        if mix == 0:
            assert carry == 12 and cancel
            passed.add(z)
            times[cancel] += 1
    assert offsets == {(-39233344336, -24605922640)}
    assert all(x[5] == 1 for x in samples if not x[10])
    assert (34, 261693967, 3718594479, 1893530111, 6696783871, 1, 22, 1, 12, 4, 0, 4, 3) in samples
    assert len(passed) == 16 and times == {2: 5, 3: 10, 4: 1}
    assert [hist[i] for i in range(7)] == [16, 76, 283, 278, 180, 56, 6]
    assert sum(x[-2] for x in samples if not x[-3]) == 60
    print("Verified 895 full-depth triples, their two integer offsets and all 16 successes.")


def forecast_checks(info, direction, times, unit, tally):
    # Keep the face hidden. The middle gaps and the digits at this depth
    # are functions of the partner alone, independent of the chosen face.
    groups = defaultdict(list)
    for y in info:
        gaps = [a-b-1 for a, b in zip([14]+times[y], times[y])]
        for i in range(1, 9):
            groups[i, direction[y], tuple(gaps[:i-1]), gaps[i-1] % 2].append(y)
    by_rank = defaultdict(list)
    for (i, _, _, _), group in groups.items():
        carries = Counter((info[y][i][1]-info[y][i][0]) % 3 for y in group)
        halves = Counter(((14 if i == 1 else times[y][i-2])-times[y][i-1]-1)//2 % 3
                         for y in group)
        assert sorted(carries.values()) == sorted(halves.values())
        spread = 1-F(sum(a*a for a in carries.values()), len(group)**2)
        if spread:
            by_rank[i].append((group, spread))
    active, errors, multiplier = Counter(), Counter(), defaultdict(lambda: F(1))
    for i, cells in by_rank.items():
        for (left, a), (right, b) in product(cells, repeat=2):
            outcomes = {(x, y): categories([info[x][i]], [info[y][i]])
                        for x, y in product(left, right)}
            counts = Counter(outcomes.values())
            wrong = "C" if counts["C"] <= counts["L"] else "L"
            assert a*b*counts[wrong] <= 4*counts["N"]
            for pair, event in outcomes.items():
                active[pair] += 1
                if event == wrong:
                    errors[pair] += 1
                    multiplier[pair] *= 1+a*b/4
    for pair in product(info, repeat=2):
        x, y = pair
        t = categories(info[x], info[y])
        if "N" not in t:
            tally["product"] += unit*multiplier[pair]
            if "C" in t and "L" in t:
                tally["active"] += int(active[pair] > 0)
                tally["errors"] += int(errors[pair] > 0)


def key_tests():
    tables, _ = literal_tables()
    rows = graph()
    raw = defaultdict(Counter)
    mass = defaultdict(Counter)
    first_kinds = Counter()
    forecasts = Counter()
    example = False
    mixed = cross = pooled = F(0)
    for u, row in rows.items():
        support = {y: tables[u] & tables[y] for y, _, _ in row}
        direction = {y: sign for y, sign, _ in row}
        info = {y: shifted(u << 11, y << 11, s, 17, v) for y, s, v in row}
        times = {y: odd(y) for y in support}
        unit = F(1, 1014*len(row))
        forecast_checks(info, direction, times, unit, forecasts)
        for ref, history in info.items():
            groups = defaultdict(list)
            lengths = {}
            for y, path in info.items():
                t = categories(path, history)
                mixed += t.count("N")*unit
                if "N" in t or "L" not in t or "C" not in t:
                    continue
                l = t.count("L")
                lengths[y] = l
                raw[l][0] += 1
                raw[l][1] += not support[y].isdisjoint(support[ref])
                raw[l][2] += direction[y] == direction[ref]
                mass[l][0] += unit
                mass[l][1] += unit*t.count("C")
                mass[l][2] += unit*l
                mass[l][3] += unit*sum(a == "C" and not b[0] for a, b in zip(t, path))
                for face in support[y]:
                    groups[direction[y], face].append(y)
            # Merge over all faces, orientations and prefixes at a fixed
            # key and reference. The third draw has probability 1/len(row).
            outcomes = [categories(info[y], history) for y in lengths]
            for col in zip(*outcomes):
                b, l = col.count("C"), col.count("L")
                if b*l:
                    pooled += 2*b*l*unit/(b+l)
                    cross += 2*b*l*unit/len(row)
            if u == 1663 and ref == 7579:
                assert (1, 0, 2) in support[ref] & support[6635] & support[6589]
                assert direction[6635] == direction[6589]
                for y in (6635, 6589):
                    assert [(a-b-1)//2 for a, b in zip([14]+times[y], times[y])] == [0, 0, 1]+[0]*6
                assert categories(info[6635], history) == "QQQLLLCCCCCQQQCCQ"
                assert categories(info[6589], history) == "QQQLCCCLCCQQCQQCQ"
                assert categories(info[6635], info[6589]) == "QQQQNNQNCQCQCQCQQ"
                example = True
            seen = set()
            for group, number in Counter(map(tuple, groups.values())).items():
                steps = {y: [(s-t-1)//2 for s, t in zip([14]+times[y], times[y])]
                         for y in group}
                for y, w in combinations(group, 2):
                    i = next(i for i, (a, b) in enumerate(zip(times[y], times[w])) if a != b)
                    if (times[y][i]-times[w][i]) % 2:
                        assert {categories(info[t], history)[i] for t in (y, w)} == {"L", "C"}
                        assert categories(info[y], info[w])[i] == "N"
                        first_kinds["odd"] += 1
                    else:
                        assert steps[y][i] != steps[w][i]
                        first_kinds["even"] += 1
                for y in group:
                    l = lengths[y]
                    wt = unit*F(number, len(support[y]))
                    if sum(steps[w] == steps[y] for w in group) > 1:
                        seen.add(y)
                        mass[l][6] += wt
                    if len(group) == 1:
                        continue
                    weights = {w: F(1, len(support[w])) for w in group}
                    for w in group:
                        # Count B,L pairs against the reference, without
                        # using the generator's pairwise carry classifier.
                        a, b = (categories(info[t], history) for t in (y, w))
                        changes = sum({x, z} == {"L", "C"} for x, z in zip(a, b))
                        assert changes == categories(info[y], info[w]).count("N")
                        mass[l][9] += wt*weights[w]*changes/sum(weights.values())
                    for i in range(9):
                        eligible = [w for w in group if times[w][:i] == times[y][:i]]
                        if len(eligible) == 1:
                            break
                        prefix = 14 if not i else times[y][i-1]
                        parity = Counter()
                        half = Counter()
                        bit = (prefix-times[y][i]-1) % 2
                        for w in eligible:
                            t = (prefix-times[w][i]-1) % 2
                            parity[t] += F(1, len(support[w]))
                            if t == bit:
                                half[steps[w][i]] += F(1, len(support[w]))
                        mass[l][7] += wt*parity[1-bit]/sum(parity.values())
                        mass[l][8] += wt*(1-half[steps[y][i]]/sum(half.values()))
                        if parity[1-bit] > parity[bit] or (bit == 1 and parity[0] == parity[1]):
                            mass[l][4] += wt
                        if min(half, key=lambda t: (-half[t], t)) != steps[y][i]:
                            mass[l][5] += wt
            for y in seen:
                raw[lengths[y]][3] += 1
    assert example
    assert (forecasts["active"], forecasts["errors"]) == (968, 520)
    assert round(10**9*forecasts["product"]) == 94196613
    print("Verified the two-sided forecast on all 28,310 ordered comparisons.")
    assert sum(c[7] for c in mass.values()) <= pooled
    assert 2*pooled**2 <= 9*cross and cross <= mixed
    assert all(first_kinds[k] > 0 for k in ("even", "odd"))
    saved = list(read("separated_keys"))
    assert [r[0] for r in saved] == list(range(1, 7)) == sorted(raw)
    for l, *rest in saved:
        assert rest == [raw[l][t] for t in range(4)]+[round(10**9*mass[l][t]) for t in range(10)]
    print("Verified both branch types, weighted counts, third comparisons and transfer.")
    print("P(A)*Theta, pooled, cross, mixed", *(float(x) for x in
          (sum(c[7] for c in mass.values()), pooled, cross, mixed)))


if __name__ == "__main__":
    rates()
    trit_tables()
    delays()
    orbit_tests()
    census()
    key_tests()
