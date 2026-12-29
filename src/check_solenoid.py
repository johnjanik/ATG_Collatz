"""Finite checks of the solenoid diagrams, ATG distances and probability laws.

Uses standard-library integer and rational arithmetic throughout.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, gcd


def shortcut(x, c=1):
    return (3*x+c)//2 if x % 2 else x//2


def trajectory(x, k, c=1):
    word = 0
    for t in range(k):
        word += (x % 2) << t
        x = shortcut(x, c)
    return x, word


def affine(word, k, c=1):
    """x maps to (P*x+C)/B, with the first letter in the low bit."""
    p, h = 1, 0
    for t in range(k):
        if word >> t & 1:
            p, h = 3*p, 3*h+c*2**t
    return p, h, 2**k


def crt(x2, x3, b, p):
    return x2+b*((x3-x2)*pow(b, -1, p) % p)


def check_circles():
    # The input projection has period B*N and the output period P*N.
    # The lift has a minus sign on the real coordinate in the diagonal model.
    tests = 0
    for k in range(11):
        b = 2**k
        for c in (1, 5):
            inputs = set()
            weights = Counter()
            for w in range(b):
                p, h, _ = affine(w, k, c)
                a = w.bit_count()
                x = -h*pow(p, -1, b) % b
                y = h*pow(b, -1, p) % p
                target, bits = trajectory(x, k, c)
                assert p == 3**a and bits == w
                assert b*target == p*x+h and (target-y) % p == 0
                assert (b*y-p*x) % (b*p) == h % (b*p)
                if c == 1:
                    assert target == y and 0 <= h <= b*p*(Fraction(1, 2**a)-Fraction(1, 3**a))
                inputs.add(x)
                weights[a] += 1
                for n in (-5, 0, 2):
                    z = x+b*n
                    assert trajectory(z, k, c) == (target+p*n, w)
                    end, letters = trajectory(z, k)
                    assert trajectory(5*z, k, 5) == (5*end, letters)
                # Independently chosen 2-adic and 3-adic coordinates.
                for j, l in ((0, 0), (1, 3), (3, 1), (4, 4)):
                    m, r = 2**j, 3**l
                    u, v = x+b*(2*w+1), 17-3*w
                    t = Fraction(w-5, 7)
                    source = crt(u % (b*m), v % r, b*m, r)-t
                    out2 = (p*u+h)//b
                    out3 = (p*v+h)*pow(b, -1, p*r)
                    dest = crt(out2 % m, out3 % (p*r), m, p*r)-p*t/b
                    assert ((p*source+h)/b-dest) % (p*m*r) == 0
                    # Shift all three output coordinates by the same integer.
                    shift = 1-2*w
                    moved = crt((out2+shift) % m, (out3+shift) % (p*r), m, p*r)
                    assert (moved-shift-p*t/b-dest) % (p*m*r) == 0
                    tests += 1
            assert inputs == set(range(b))
            assert weights == {a: comb(k, a) for a in range(k+1)}
    print(f"Checked {tests:,} affine circle diagrams and all slope multiplicities through 10 bits.")


def joint_index(left, right, inverse):
    # The sum lattice has index the gcd of the 2-by-2 minors.
    def columns(matrix):
        p, h, b = matrix
        if inverse:
            p, h, b = b, -h, p
        return (p, 0), (h, b)
    index_sum = 0
    vectors = columns(left)+columns(right)
    for (a, b), (c, d) in combinations_with_replacement(vectors, 2):
        index_sum = gcd(index_sum, a*d-b*c)
    return left[0]*left[2]*right[0]*right[2]//index_sum


def tree_answer(left, right, inverse):
    # A ball at prime p is represented by (modulus, center residue).
    # Use distance in edges, exponentiated with base p.
    def balls(matrix):
        p, h, b = matrix
        if inverse:
            return (b, -h*pow(p, -1, b) % b), (Fraction(1, p), 0)
        return (Fraction(1, b), 0), (p, h*pow(b, -1, p) % p)
    value = Fraction(1)
    for (m, x), (n, y) in zip(balls(left), balls(right)):
        if m <= 1 or n <= 1:
            ancestor = min(m, n)
        else:
            ancestor = gcd(m, n, x-y)
        value *= m*n/ancestor**2
    return value


def check_prices():
    families = [[affine(w, k, c) for k in range(7) for w in range(2**k)]
                for c in (1, 5)]
    count = 0
    for i, j in combinations_with_replacement(range(len(families[0])), 2):
        for inverse in (False, True):
            values = []
            for family in families:
                x, y = family[i], family[j]
                joint = joint_index(x, y, inverse)
                observed = Fraction(joint**2, x[0]*x[2]*y[0]*y[2])
                assert observed == tree_answer(x, y, inverse)
                values.append(observed)
                count += 1
            assert values[0] == values[1]
    print(f"Checked {count:,} joint rank distances against tree paths, including the +5 rule.")


def check_lifts():
    # Evaluate a word in the affine maps on dyadic labels.
    for x in [Fraction(k, 4) for k in range(-100, 101)]:
        for c in (1, 5, 7):
            def even(u):
                return u/2

            def odd(u):
                return (3*u+c)/2

            def undo_odd(u):
                return (2*u-c)/3

            # A^-2 (B A) (A B)^-1 A^2 is translation by c.
            assert 4*odd(even(undo_odd(2*even(even(x))))) == x+c
    # Projection of the kernel of multiplication by 5 in each tested circle.
    for m, n in product(range(5), repeat=2):
        size = 2**m*3**n
        coords = [(crt(r*pow(5, -1, 2**m) % 2**m, r*pow(5, -1, 3**n) % 3**n,
                        2**m, 3**n)-Fraction(r, 5)) % size for r in range(5)]
        assert len(set(coords)) == 5 and all(5*z % size == 0 for z in coords)
    print("Checked the translation word and the five distinct kernel labels at 25 levels.")


def stationary(j):
    if not j:
        return [Fraction(1)]
    # A geometric waiting time reduced modulo the order of 2 mod 3^j.
    size, period = 3**j, 2*3**(j-1)
    law = [Fraction(0)]*size
    for r, p in enumerate(stationary(j-1)):
        for w in range(1, period+1):
            dest = (1+3*r)*pow(2, -w, size) % size
            law[dest] += p*Fraction(2**(period-w), 2**period-1)
    return law


def check_stationary():
    trials = 0
    for j in range(5):
        size = 3**j
        law = stationary(j)
        assert sum(law) == 1
        after = [Fraction(0)]*size
        for r, prob in enumerate(law):
            for a in (0, 1):
                after[((3**a*r+a)*pow(2, -1, size)) % size] += prob/2
        assert law == after
        if j:
            assert all(not law[r] for r in range(0, size, 3))
        for s in range(9):
            rare = Fraction(sum(comb(s, d) for d in range(min(j, s+1))), 2**s)
            for i in (0, 1, 3):
                period = 2**(s+i)
                for n in (37, 128, 523, 2059):
                    hist = Counter()
                    for x in range(1, n+1):
                        z = trajectory(x, s)[0]
                        hist[z % 2**i, z % size] += 1
                    tv = sum(abs(Fraction(hist[a, r], n)-p/2**i)
                             for a in range(2**i) for r, p in enumerate(law))/2
                    rem = n % period
                    assert tv <= rare+Fraction(rem*(period-rem), n*period)
                    trials += 1
    assert stationary(1) == [0, Fraction(1, 3), Fraction(2, 3)]
    print(f"Verified stationarity through four trits and {trials} finite sample bounds.")


def check_shadow():
    count, longest = 0, 0
    for x in range(1, 4097):
        for y in (-5, -7, -10):
            u, v, k, a = x, y, 0, 0
            while u % 2 == v % 2:
                k += 1
                a += u % 2
                u, v = shortcut(u), shortcut(v)
                assert v in (-5, -7, -10)
                assert (x-y) % 2**k == (u-v) % 3**a == 0
                assert (x-y)*3**a == (u-v)*2**k
                assert a >= (2*k)//3
                longest = max(k, longest)
                count += 1
    print(f"Verified {count:,} matches to the negative cycle. Longest prefix length {longest}.")


def check_cells():
    # Find representatives in each small simultaneous residue cell by
    # elementary backward iteration, then replay both forward orbits.
    cells = 0
    for m in range(6):
        for x in range(2**m):
            k = m
            _, word = trajectory(x, m)
            if not word:
                word = 1 << m
                k += 1
            p, h, b = affine(word, k)
            for j in range(3):
                for z in range(3**j):
                    for r in (1, -5):
                        modulus = p*3**j
                        limit = 2*modulus//3
                        for t in range(limit):
                            num = (b*r << t)-h
                            if num % modulus == p*z:
                                break
                        else:
                            raise AssertionError("missed cell")
                        if num*r <= 0:
                            t += limit
                            num = (b*r << t)-h
                        start = num//p
                        assert start*r > 0 and start % (2**m) == x and start % 3**j == z
                        y, bits = trajectory(start, k)
                        assert y == r << t and bits == word
                        assert trajectory(y, t)[0] == r
                    cells += 1
    print(f"Verified both signs in all {cells:,} cells through five bits and two trits.")


def check_antipodes():
    # Keep the whole set fixed through the backward comparison.
    trials = cones = 0
    for labels in ((1,), (-5,), (3, 7), (19, 31, 41), (1, 5, 7, 19)):
        m = len(labels)
        length = 2*m-m.bit_count()
        for shift in range(-32, 32):
            starts = [x+shift for x in labels]
            rows = [Counter({0: m})]
            excess = {}
            for s in range(1, 14):
                row = Counter(trajectory(x, s)[1].bit_count() for x in starts)
                prev = rows[-1]
                rows.append(row)
                for d in range(s+1):
                    excess[s, d] = 2*row[d]-prev[d]-prev[d-1]
                for j in range(4):
                    h = 2**(s-1)*3**j
                    other = Counter()
                    for x in starts:
                        a, w = trajectory(x, s-1)
                        b, v = trajectory(x+h, s-1)
                        assert v == w and b-a == 3**(j+w.bit_count())
                        other[trajectory(x+h, s)[1].bit_count()] += 1
                    for d in range(s+1):
                        assert excess[s, d] == row[d]-other[d]
                        trials += 1
                if s > length:
                    for d in row:
                        assert any(excess.get((s-i, d-j), 0) > 0
                                   for i in range(length) for j in range(i+1))
                        cones += 1
    print(f"Checked {trials:,} antipodal differences and {cones:,} occupied cells with their layers.")



if __name__ == "__main__":
    check_circles()
    check_prices()
    check_lifts()
    check_stationary()
    check_shadow()
    check_cells()
    check_antipodes()
