"""Check Collatz progressions using whole-word arithmetic and explicit bit trials."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

from check_collision_energy import link, minimum
from check_cross_histories import bounds, cost
from check_increments import read
from check_shared import DL, DU, PL, PU, entropy, kl, logs


def constants():
    assert PL * logs(3)[1] < 1 < PU * logs(3)[0]
    assert DL < entropy(PU, 1) and entropy(PL, 0) < DU
    assert 19*(1-DL) < 1 < 20*(1-DU)
    tau, eta = F(".63038"), F("1.000332944332")
    assert bounds(read("cross_moments"))[9] < (eta-1)*eta**201
    rate = F("497.11")
    assert 10**6*(logs(eta)[1]+18*cost(tau)) < rate
    k0, c = F(".05124"), F(".10128")
    assert kl(F(1, 2), PL, 0) > k0
    assert (2*PL-1)*logs(PL/(1-PL))[0]/2 > c
    slack = 6*F("125.15")+F("14.9705")+F("42.5")-724
    assert slack == F("84.3705")
    prefix = 10*552+rate/2-724
    assert prefix == F("5044.555")
    price = F("4618.6")
    assert prefix/2+6+(F(3, 2)/k0-F(9, 2))*slack < price
    assert price + 3*520 + 552 - F("288.997") < 6442
    small = F("4.688")
    assert slack/18 < small and small + 4 + 552 - F("288.997") < 272
    assert slack/k0/c < 16258 and slack/c < 834 and (slack+small)/c < 880
    for t, s in ((F(".084"), price), (F(".00174"), small)):
        u = (PL-t/2)/(1-t)
        assert 10**6*(DL-t-(1-t)*entropy(u, 0)) > slack+s
    print("Checked prefix, step, loss, parity distance and dispersion constants.")


D, A, G, T = 3**33, 2**56, 3**31, 3**20
FOLD = pow(A, -1, D)
CUTS = ((4, 3, 0), (7, 5, 0), (20, 12, 20), (11, 7, 0), (10, 6, 10))


def window_bounds():
    length, ell, price, xi = 949900, F("40.77"), F("84.3705"), F(".10128")
    assert 10**6*DL > length
    assert 724-5*F("125.15")-F("14.9705")-F("42.5") > ell

    def upper(dist):
        # Round the square root down before applying increasing binary entropy.
        a = 10**15
        t = (1-F(isqrt(a*a*(length-2*dist)//length), a))/2
        assert 0 < t < F(1, 2)
        return length*entropy(t, 0)

    for c, f, n, runs, dist, height in (
        (0, 412, 1, 1018, 8997, 520),
        (300, 141, 2, 987, 8662, 520),
        (400, 86, 3, 943, 8163, 520),
        (500, 53, 7, 884, 7561, 520),
        (550, 44, 13, 851, 7192, 520),
        (610, ell, 1000, 810, 6863, 520),
        (0, 650, 1, 1459, 13697, 0),
    ):
        assert length//(c+f+height+1) == runs
        assert (price+c+n*(f-ell))*(n+1) < xi*n*dist
        assert runs*ell > upper(dist)
    assert upper(8997) < 41379 and 1018*ell == F("41503.86")
    for c, height, dist, cutoff in ((610, 520, 6863, 32882), (6900, 0, 880, 5511)):
        b = c+height+1
        assert length*b > (b+F("125.15"))**2
        assert ell*(length/(b+ell)-1) > cutoff > upper(dist)
    print("Checked seven progression tests and both exclusions on full families.")


def pieces(n, k, a):
    for indices in combinations(range(n), k):
        w = sum(2**i for i in indices)
        if minimum(w, n) == a:
            yield w


def stiff(s, y, z, six=()):
    # A signed equality is an equality between disjoint subsets of equal size.
    pairs = combinations(range(4), 2) if six else ((0, k) for k in (1, 2, 3))
    for j, k in pairs:
        extra = tuple(v-j*s for v in six)
        gap = (k-j)*s
        sums = {(0, 0): (0, 0, 0, 0)}
        for i, v in enumerate((0, y, z, gap, y+gap, z+gap)+extra):
            for (n, a), (b, c, e, f) in list(sums.items()):
                profile = (b+(i in (1, 4)), c+(i in (2, 5)),
                           e+(3 <= i < 6), f+((1 << i) if i >= 6 else 0))
                if sums.setdefault((n+1, a+v), profile) != profile:
                    return False
    return True


def support(pool, slots, s):
    a, b, _, r, c = pool
    outer = [(u+(v << 4), w, d) for u, v, w, d in product(a, b, r, c)]
    base = [u+(w << 31)+(d << 42) for u, w, d in outer]
    shift = [link(x << 11)*3**13 for x in slots]
    # Inserting the middle multiplies the contributions to its left by 3^12.
    phases = []
    for i, x in enumerate(base):
        left = link(x % 2048)*3**25
        right = link(x//2**31) << 31
        assert link(x) == left//3**12+right
        row = [((left+right+v)*FOLD) % D for v in shift]
        if i % 47 == 0:
            for j, w in enumerate(slots):
                word = x+(w << 11)
                assert minimum(word, 52) == 0
                assert link(word)*FOLD % D == row[j]
        phases.append(row)
    common, bins = {}, set()
    raw = kept = 0
    for i, (u, v) in enumerate(product(a, b)):
        layers = []
        for j in range(4):
            cells = set()
            for h in range(900*i, 900*i+900):
                row = phases[h]
                pos = row[6+j::4]
                if len({p//G for p in row[:6]+pos}) == 1:
                    assert pos == sorted(pos) and len(set(row[:6]+pos)) == 9
                    cells.add(divmod(h % 900, 30))
            layers.append(cells)
        raw += len(set.intersection(*layers))
        for cells in layers:
            while True:
                nr, nc = Counter(x for x, y in cells), Counter(y for x, y in cells)
                bad = {(x, y) for x, y in cells if min(nr[x], nc[y]) < 6}
                if not bad:
                    break
                cells -= bad
        common[u, v] = active = set.intersection(*layers)
        kept += len(active)
        for h, k in active:
            row = phases[900*i+30*h+k]
            bins.add(row[0]//G)
            assert len({p//G for p in row}) == 1
            for j in range(6, 18, 4):
                assert all(row[f+1]-row[f] == s*3**13 for f in range(j, j+3))
    faces = sum(len(set.intersection(*(common[key] for key in product(a, pair))))
                for pair in combinations(b, 2))
    return raw, kept, len(bins), faces, 4*faces


def sign_at(x, j):
    for _ in range(j):
        x = (3*x+1)//2 if x % 2 else x//2
    return 2*(x % 2)-1


def trials(lines, x, s, y, z):
    slope = 2**45*s//3**12
    scores = Counter()
    for t, j in product(range(4), range(19)):
        joint = 0
        for line, off in zip(lines, (0, y, z)):
            inputs = [2**45*(x+off+i*s)//3**12-link(w)//3**12 for i, w in enumerate(line)]
            assert all((u*3**12+link(w)) % 2**20 == 0 for u, w in zip(inputs, line))
            total = 0
            for k in (0, 1):
                sets = [[i for i in range(4) if (i-t) % (2 << k) == digit << k]
                        for digit in (0, 1)]
                guesses = []
                for bit in (0, 1):
                    trial = slope % 2**j + (bit << j)
                    def predict(i):
                        error = inputs[i]-inputs[t]-(i-t)*slope
                        assert abs(error) <= 24
                        return sign_at(inputs[t]+(i-t)*trial+error, j+k)
                    a, b = (sum(predict(i) for i in child) for child in sets)
                    guesses.append(a*b*4//len(sets[0])**2)
                assert guesses[0] == -guesses[1]
                total += guesses[(slope >> j) & 1]
            scores[1, (total > 0)-(total < 0)] += 1
            joint += total
        scores[3, (joint > 0)-(joint < 0)] += 1
    distance = sum((a ^ b).bit_count() for line in lines for a, b in combinations(line, 2))
    return (*(scores[k, i] for k in (3, 1) for i in (1, 0, -1)), distance)


def check():
    pool = [list(pieces(*p)) for p in CUTS]
    assert list(map(len, pool)) == [2, 7, 11433, 30, 30]
    words = {link(w << 11)*3**13*FOLD % D//3**13: w for w in pool[2]}
    assert len(words) == 11433
    rows = list(read("stride"))
    assert len(rows) == len(set(row[0] for row in rows)) == 12
    # Search by the two endpoints of each four-term progression.
    starts = {}
    cycle = sorted(words) + [w+T for w in sorted(words)]
    for i, a in enumerate(sorted(words)):
        j = i+1
        while cycle[j]-a < 3**18:
            step, remainder = divmod(cycle[j]-a, 3)
            if remainder == 0 and (a+step) % T in words and (a+2*step) % T in words:
                starts.setdefault(step, set()).add(a)
            j += 1
    candidates = {}
    for step, points in starts.items():
        if len(points) >= 3:
            triples = [(c, b, a) for a in points
                       for b, c in combinations(sorted((w-a) % T for w in points), 2)
                       if 3*step < b < c-3*step and c+3*step < 3**18]
            valid = [p for p in triples if stiff(step, p[1], p[0])]
            if valid:
                candidates[step] = len(triples), len(valid), min(valid)
    assert sorted(candidates) == [row[0] for row in rows]
    for row in rows:
        s, count, sep, good, x, y, z = row[:7]
        six = row[7:13]
        assert len(starts[s]) == count
        assert candidates[s] == (sep, good, (z, y, x))
        assert stiff(s, y, z, six)
        lines = [[words[(x+u+i*s) % T] for i in range(4)] for u in (0, y, z)]
        slots = [words[(x+u) % T] for u in six] + sum(lines, [])
        assert len(set(slots)) == 18
        assert support(pool, slots, s) == row[13:18]
        assert trials(lines, x, s, y, z) == row[18:]
    assert [sum(col) for col in list(zip(*rows))[13:]] == [
        63515, 58368, 99, 6841, 27364, 670, 44, 198, 1894, 262, 580, 1216]
    assert sum(row[16] > 0 for row in rows) == 7
    print("Checked 12 steps, 6,841 common rectangles and 912 pooled bit predictions.")


if __name__ == "__main__":
    constants()
    window_bounds()
    check()
