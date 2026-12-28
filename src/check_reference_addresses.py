"""Certificates for the common initial pieces and the two conditional laws."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

from check_collision_energy import link, minimum
from check_shared import PU
from matching_depth import Q, R, STEP, phase_checks, carry_checks
from quotient_precision import weight


def pieces():
    # Cover the worst possible loss factor 2^f/3^l, strictly above 1/2.
    assert 1 < STEP*R/(2*(1-Q)) < STEP/(1-Q) < 3
    assert 8*PU/20 < PU/2 and 28*PU < 18
    assert 2*Q > 1 and 2*Q*Q < 1 and F(9, 2**17) < F(1, 10000)
    catalog = {}
    for w in (5, 6):
        x = (1 << w)-1
        y = x+(1 << (w-1))
        assert x.bit_count() == y.bit_count() == w
        assert minimum(x, 8) == minimum(y, 8) == (8 if w == 5 else 0)
        assert link(y)-link(x) == 1 << (w-1)
        catalog[w] = x, y
    for q in range(1, 13):
        l = weight(8*q)
        f = (3**l).bit_length()-1
        assert f in (8*q, 8*q+1) and 2**f < 3**l < 2**(f+1)
        blocks = [catalog[weight(8*i+8)-weight(8*i)] for i in range(q)]
        tags = set()
        for code in product(*blocks):
            word = sum(x << (8*i) for i, x in enumerate(code))
            assert word.bit_count() == l and minimum(word, f) == 0
            tags.add(link(word) % 3**l)
        assert len(tags) == 2**q
    for n in (480, 560, 640):
        q, h = n//20, n//2-16
        l = weight(8*q)
        f = (3**l).bit_length()-1
        m = 2*3**(18*n+69+l)-h
        assert pow(2, m+h, 3**(18*n+70+l)) == 1
        assert 2*3**(l+14) < 2**h
        for start in (STEP, STEP*R):
            size = start*F(2**f, 3**l)
            a, b = Q.numerator, Q.denominator
            for v in range(33):
                # Remaining error in units of 1/(32*size.denominator*b**i).
                rem, leading = v*size.denominator, 32*size.numerator
                for _ in range(n):
                    rem = (rem-int(rem >= leading)*leading)*b
                    leading *= a
                    assert 0 <= rem*(b-a) <= leading*b
                assert rem*10000*3*2**h < 64*size.denominator*b**n
    print('Verified all 8190 short address words, the phase cover and both changes.')


def law(bits, q, used, groups):
    # Each key ranges over the last q-used address bits and all 36 cells.
    # The equally repeated cells factor out below. Test all decisions after
    # the part of the message disclosed by the first address bits.
    labels = list(product(range(groups), range(1 << bits)))
    at = {i: [z for z in range(1 << q) if z % (1 << used) == i[1] % (1 << used)]
          for i in labels}
    assert {len(v) for v in at.values()} == {2**(q-used)}
    joint = [(i, z) for i in labels for z in at[i]]
    assert len(set(joint)) == len(joint)
    information = F(0)
    for role, j in product(range(groups), range(bits)):
        # A role is the active group at this decision. An opposite group hits.
        all_z = Counter(z for _, z in joint)
        fail_z = Counter(z for i, z in joint if i[0] == role)
        assert all(groups*fail_z[z] == count for z, count in all_z.items())
        total = len(joint)
        for g in range(groups):
            for v in range(1 << used):
                sample = [(i, z) for i, z in joint if i[0] == g and i[1] % (1 << used) == v]
                counts = Counter(z for _, z in sample)
                for z, u in all_z.items():
                    a = F(counts[z]*total, len(sample)*u)
                    assert a == (2**used if z % (1 << used) == v else 0)
                    if a:
                        b = F((g == role)*u, fail_z[z])
                        assert b == groups*(g == role)
        nodes = Counter((z, i[1] % (1 << j), (i[1] >> j) % 2)
                        for i, z in joint if i[0] == role)
        for (z, prefix, b), val in nodes.items():
            other = nodes[z, prefix, 1-b]
            assert other == (val if j >= used else 0)
            if other:
                information += F(val, total)*F(groups-1, groups)
    assert information == F((bits-used)*(groups-1), groups)


if __name__ == '__main__':
    phase_checks()
    carry_checks()
    pieces()
    for q in range(1, 6):
        for used, groups in product(range(q+1), (1, 2)):
            law(6, q, used, groups)
    print('Verified reference ratios and choice entropy for 40 small address laws.')
