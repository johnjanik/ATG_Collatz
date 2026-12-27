"""Exact checks of the potentials, entropy bounds and two carry experiments."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial

from check_carry_windows import graph
from check_divisor_lists import literal_tables
from check_increments import read
from check_parity_residence import majorant
from check_shared import DL, DU, PL, PU, entropy, logs


def certificate():
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    assert 1 > 19*(1-DL+F(520, 10**6))
    c, lam, a = F("2.75"), F(".15"), F("1.889")
    start, one, many, eps, s = [F(x, 10**10) for x in
                                (37037840902, 10975643716, 11531303108,
                                 1486508894, 4825530019)]
    assert s**2 > PL*(1-PL)
    for value, exponent in [(start, a), (one, F(1, 18)+F(".525")*lam),
                            (many, F(1, 18)+lam), (eps, -c)]:
        assert logs(value)[0] > exponent
    # Reconstruct actual queues, including every length-eight and
    # length-nine queue. Longer queues never leave the overflow class
    # in one step and have exactly the same two possible front updates.
    values = {}
    for n, bits, num in read("odd_queues"):
        assert n == -1 or 1 <= n <= 7
        assert 0 <= bits < (1 << max(n, 1)) and num > 0
        assert (n, bits) not in values
        values[n, bits] = F(num, 10**10)
    assert len(values) == 256

    def potential(queue):
        if not queue:
            return F(1)
        if len(queue) > 7:
            return values[-1, queue[0]]
        return values[len(queue), int("".join(map(str, queue)), 2)]

    def total(queue, xor):
        value = 0
        for lead in (0, 1):
            lag = lead ^ xor
            prob = s if xor else PU if lead else 1-PL
            if lag and not queue[0]:
                prob *= eps
            new = queue[lag:]+(1,)*lead
            value += prob*potential(tuple(1-t for t in new))
        return value*(one if len(queue) == 1 else many)

    checks = 0
    for n in range(1, 10):
        for q in product((0, 1), repeat=n):
            for xor in (0, 1):
                assert total(q, xor) <= potential(q)
                checks += 1
    assert start*s*(total((0,), 0)+total((0,), 1)) < 1
    print(f"Verified {checks:,} active inequalities for all front transitions and the start.")

    assert majorant(F(3)) < F(".03") and majorant(F("7.5")) < F(".000045")
    assert F(".03") <= 1-2*F(".4") and F(".03") <= F(".05")*(1-F(".4"))
    u = F(".00007249")
    assert logs(u)[0] > -18*(a-lam*F("7.5"))
    penalty = 45*lam+10**6*logs(1+u)[1]/18
    assert penalty < F("12.56")
    rate = 724-5*F("125.15")-F("14.9705")-F("42.5")
    sigma = F("125.15")-rate
    assert rate == F("40.7795") and sigma == F("84.3705")
    rho, gamma = F("20.96"), F(893, 495)
    assert 19*lam*rate+19*(rate-sigma)/18-F("12.56") > c*rho
    assert gamma*c == 19*lam+F(38, 18)
    for x, s, target in ((0, "4", "11.609"), (5, ".795", "4.874"),
                         (10, ".41", "1.973"), (15, ".185", ".521"),
                         (18, ".084", ".121"), (20, ".026", ".012")):
        s = F(s)
        # Finite Taylor sum lower bounds exp(gamma*s).
        exp_low = sum((gamma*s)**i/factorial(i) for i in range(41))
        assert rho/gamma*(1-1/exp_low)-x*s > F(target)
    # Use the circular-window entropy estimate for a tilted comparison.
    beta = F("37.015")
    t = F(".00007239")
    b_max = -logs(1-t)[0]
    a_max = logs(2*(1-t)/t)[1]/F("1.9992")
    assert (1-DL-F(10, 10**6))*PU*10**6 < 31569 < 630929 < PL*10**6
    assert (beta/31569-b_max)*630929 > F("91.30")*a_max
    for cap, secant, disagreement, signs, carry in (
        (12, "2.25", "58.815", ".333", "58.48"),
        (15, "1.5", "50.691", "1.664", "49.02"),
        (18, "1.25", "42.566", "2.764", "39.80"),
        (20, "1", "37.150", "3.432", "33.71"),
        (25, ".795", "23.609", "5.040", "18.56"),
        (30, ".795", "10.068", "6.600", "3.46"),
        (31, ".795", "7.360", "6.912", ".44"),
    ):
        secant = F(secant)
        exp_low = sum((gamma*secant)**i/factorial(i) for i in range(41))
        low = rho/gamma*(1-1/exp_low)
        assert (cap-low)/(4-secant) < F(signs)
        assert ((beta-cap)/31569-b_max)*630929 > F(disagreement)*a_max
        assert F(disagreement)-F(signs) > F(carry)
    alpha = logs(3)[1]
    assert PU*10**6 < 630930
    assert beta > F("23.35")*alpha
    assert beta > F("16.61")*alpha+31569*b_max+a_max
    assert beta*630929/31569 > F("739.77") > 332*alpha+630930*b_max+20*a_max
    print("Verified the window, entropy, differential, tail, carry and sign concentration estimates.")
    return start, one, many, eps


def offsets(factors):
    n = 9
    words = []
    for a in range(1 << n):
        word = []
        for _ in range(n):
            bit = a & 1
            word.append(bit)
            a = (a*3+1)//2 if bit else a//2
        words.append(word)
    assert len(set(map(tuple, words))) == 1 << n
    odd = [[i for i, bit in enumerate(w) if bit] for w in words]
    start, one, many, eps = factors
    checks = total = 0
    for z in range(1 << n):
        hist = Counter()
        for x, a in enumerate(words):
            y = (x+z) % len(words)
            b = words[y]
            if len(odd[x]) != len(odd[y]):
                continue
            queue = []
            entries = single = long = charged = lag = 0
            for i, (e, f) in enumerate(zip(a, b)):
                if lag:
                    single += abs(lag) == 1
                    long += abs(lag) >= 2
                    leadbit, lagbit = (e, f) if lag > 0 else (f, e)
                    if lagbit:
                        charged += not queue.pop(0)
                    if leadbit:
                        queue.append(1)
                elif e != f:
                    entries += 1
                    queue.append(1)
                    assert i+1 < n
                    t = x ^ (1 << i)
                    other = (t+z) % len(words)
                    assert words[t][i] != e and words[other][i] != f
                    assert (words[t][i+1] ^ words[other][i+1]) != (a[i+1] ^ b[i+1])
                    checks += 1
                lag += e-f
                queue = [1-r for r in queue]
                assert abs(lag) == len(queue)
            assert not queue
            assert charged == sum((u-v) % 2 for u, v in zip(odd[x], odd[y]))
            hist[len(odd[x]), entries, single, long, charged] += 1
            total += 1
        # Even the outward-rounded multipliers work at a test bias.
        p = F(".63092975357145")
        mass = sum(f*p**k*(1-p)**(n-k)*start**r*one**u*many**v*eps**j
                   for (k, r, u, v, j), f in hist.items())
        assert mass <= 1
    assert total == comb(2*n, n)
    print(f"Verified {total:,} equal-weight leaves and {checks:,} two-step starts.")


def history(x, y, sign, number, k):
    xs = [i for i in range(x.bit_length()-1, -1, -1) if x >> i & 1]
    ys = [i for i in range(y.bit_length()-1, -1, -1) if y >> i & 1]
    terms = [sign*((1 << b)-(1 << a)) for a, b in zip(xs, ys)]
    terms += [0]*(k-len(terms))
    result = []
    for j, delta in enumerate(terms):
        digit = number//3**j % 3
        carry = sum(v*3**t for t, v in enumerate(terms[:j]))//3**j % 3
        assert (digit-carry) % 3 == delta % 3
        result.append((digit, carry))
    return result


def compare(x, y):
    carry = sign = reinforce = cancel = 0
    first = None
    for j, ((a, c), (b, t)) in enumerate(zip(x, y)):
        if a == b:
            cancel += c != t
            continue
        alone = (a-b-c+t) % 3 == 0
        if first is None:
            first = (alone, alone and j > 0 and x[j-1][1] != y[j-1][1])
        carry += alone
        sign += c == t
        reinforce += c != t and not alone
    return (sign+reinforce+cancel, carry, sign, reinforce, cancel), first


def census():
    # Enumerate odd times backwards using a survival cutoff for each rank.
    # Compute whole links directly and store just one integer per singleton.
    saved = list(read("carry_triples"))
    assert [row[0] for row in saved] == list(range(8, 28))
    example = False
    for m, k, h, r, *expected in saved:
        assert 3**(k-1) < 2**m < 3**k
        den = k**k*(m-k)**(m-k)
        assert 2**h*den <= m**m < 2**(h+1)*den
        d, a = 3**k, 2**(m+h)
        v = (d+k*3**(k-1)//2**m)//2**h
        assert 3**r <= 2*v+1 < 3**(r+1)
        coeff = [pow(a, -1, d)*3**j % d for j in range(k)]
        limit = [(3**i).bit_length()-1 for i in range(k)]
        bins, collisions = {}, defaultdict(list)

        def visit(i, hi, mask, value):
            if i < 0:
                z, nu = divmod(value % d, 3**r)
                if z in bins:
                    collisions[z].append((nu, mask))
                else:
                    bins[z] = (nu << m) | mask
                return
            for t in range(i, min(hi, limit[i]+1)):
                visit(i-1, t, mask | 1 << t, value+(coeff[k-i-1] << t))

        visit(k-1, m, 0, 0)
        counts = [len(bins), len(bins)]+[0]*10
        for z, rest in collisions.items():
            counts[0] += len(rest)
            row = [divmod(bins[z], 1 << m)]+rest
            if m == 27 and z == 2288226:
                assert sorted(row) == [(1, 16569851), (5, 7335263), (14, 23851767)]
            for nu, x in row:
                counts[2] += sum(t != nu for t, _ in row)
                if len(row) < 3:
                    continue
                words = [history(x, y, 1 if t > nu else -1, a*abs(t-nu), k)
                         for t, y in row if t != nu]
                for b, c in combinations(words, 2):
                    stats, which = compare(b, c)
                    counts[3] += 1
                    if which is not None:
                        counts[4] += 1
                        counts[5] += which[0]
                        counts[6] += which[1]
                    for i, t in enumerate(stats, 7):
                        counts[i] += t
                    if m == 27 and z == 2288226 and nu == 1:
                        example = True
                        assert which == (True, True) and stats[:2] == (7, 9)
                        assert sum(stats[1:4]) == 12
                        assert sorted([b[:3], c[:3]]) == [
                            [(2, 0), (1, 0), (1, 1)], [(2, 0), (1, 1), (0, 0)]]

        assert counts == expected, (m, counts, expected)
    assert example
    print("Rebuilt all exact-bin scalar comparisons at entropy depth for lengths 8–27.")


def laws():
    # Explicit sets of (early choice, row, column) from whole-word quotients.
    tables, _ = literal_tables()
    edges = graph()
    raw, mass = Counter(), defaultdict(lambda: [F(0)]*6)
    total = (1014, 1014, 28310, 866378)
    scale = 10**23

    def add(law, stats, wt):
        j, c, s, r, l = stats
        sums = mass[law, j]
        for i, t in enumerate((1, c, s, r, l, c+s+r)):
            sums[i] += wt*t

    terms = 0
    for u, row in edges.items():
        faces = [tables[u] & tables[v] for v, _, _ in row]
        sizes = list(map(len, faces))
        weights = [F(1, n) for n in sizes]
        data = [history(u << 11, v << 11, sign, value, 17) for v, sign, value in row]
        # Check the pointwise inequality of Proposition 8 on every rank.
        for column in zip(*data):
            atoms = Counter((d-c) % 3 for d, c in column)
            unequal = carry = 0
            for (d, c), (e, b) in product(column, repeat=2):
                unequal += d != e
                carry += d != e and (d-c-e+b) % 3 == 0
            assert carry*len(column) <= unequal*max(atoms.values())
        by_face = defaultdict(list)
        for i, a in enumerate(faces):
            for face in a:
                by_face[face].append(i)
        groups = Counter(map(tuple, by_face.values()))
        matrix = {}
        for i, j in product(range(len(row)), repeat=2):
            stats = matrix[i, j] = compare(data[i], data[j])[0]
            for law in range(4):
                if law != 1 or not faces[i].isdisjoint(faces[j]):
                    raw[law, stats[0]] += 1
            add(0, stats, F(1, len(row)))
            add(2, stats, 1)
            add(3, stats, F(sizes[i]*sizes[j], sum(sizes)))
        # Per pair, accumulate reciprocal normalizers over common faces.
        # Floor only the summed reciprocal for each face pattern. At most
        # 17/scale error per term, since inverse frequencies are <= 1.
        overlap = Counter()
        for ids, nr in groups.items():
            w = scale*nr//sum(weights[i] for i in ids)
            for ij in product(ids, repeat=2):
                overlap[ij] += w
                terms += 1
        for (i, j), num in overlap.items():
            add(1, matrix[i, j], F(num, scale*sizes[i]*sizes[j]))
        # At random-mask inclusion 1/2, summing over all subsets of
        # the nine varying ranks gives the same transform as 2**(-J).
        path = [[(d-c) % 3 for d, c in t[:9]] for t in data]
        direct = sum(2**(9-v[0]) for v in matrix.values())
        projected = 0
        for mask in range(512):
            cols = [j for j in range(9) if mask >> j & 1]
            freq = Counter(tuple(p[j] for j in cols) for p in path)
            projected += sum(t*t for t in freq.values())
        assert direct == projected
    assert tuple(sum(n for (i, _), n in raw.items() if i == law)
                 for law in range(4)) == (28310, 25722, 28310, 28310)
    saved = list(read("carry_laws"))
    assert [(r[0], r[1]) for r in saved] == sorted(raw) == sorted(mass)
    for i, j, n, *stats in saved:
        assert n == raw[i, j]
        for x, value in zip(mass[i, j], stats, strict=True):
            err = F(17*terms, scale) if i == 1 else 0
            assert round(x*10**9/total[i]) == round((x+err)*10**9/total[i]) == value
    # Check the tilted means from exact law 0, before ppb rounding.
    for rate, target in ((0, (0, 40436, 74705, 103548)),
                         (1, (26846, 14839, 69047, 79739)),
                         (2, (35535, 4738, 54911, 58446)),
                         (4, (39927, 880, 41532, 42224)),
                         (None, (41153, 0, 36818, 36818))):
        def weighted(index, distance=False):
            return sum(t[index]*(j if distance else 1)/2**((rate or 0)*j)
                       for (i, j), t in mass.items() if not i and (rate is not None or not j))

        z = weighted(0)
        assert all(round(-b*10000) == target[0] for b in logs(z/total[0]))
        assert tuple(round(10000*v/z) for v in
                     (weighted(0, True), weighted(1), weighted(5))) == target[1:]
    print(f"Checked {len(saved)} weighted rows and every sign mask at all {len(edges)} keys.")


if __name__ == "__main__":
    offsets(certificate())
    census()
    laws()
