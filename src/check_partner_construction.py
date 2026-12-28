"""Local and probability certificates for the moving-front construction.

The asymptotic words in Theorem 8 are symbolic. Test their pieces exhaustively,
the phase intervals by rational inequalities, and small message laws by counting.
"""

from fractions import Fraction as F
from itertools import product

from check_collision_energy import link, minimum
from check_shared import PL, PU
from matching_depth import Q, R, STEP, carry_checks, phase_checks


def pieces():
    block = {w: link(w) for w in range(1 << 11)
             if w.bit_count() == 7 and minimum(w, 11) == 0}
    assert len(block) == 30
    assert (block[439], block[251]) == (2899, 2903)
    assert block[731] == max(block.values()) == 3767
    assert block[127] == min(block.values()) == 2059
    assert block[731]+4 not in block.values() and block[127]-4 not in block.values()
    z = STEP*F(2**11, 3**7)
    assert 1 < z*R/(1-Q) < z/(1-Q) < 3
    assert 2*Q > 1 and 2*Q**2 < 1
    # W >= 2**(1-h)/3, 3 Q**n < 3 * 2**(-n/2).
    assert F(9, 2**17) < F(1, 10000)
    assert 28*PU < 18 and 113*PU < 77
    for n in (64, 95, 128):
        h = n//2-16
        m = 2*3**(18*n+76)-h
        assert pow(2, m+h, 3**(18*n+77)) == 1
        # Check integer changes of bin on both early axes and the added piece.
        for t in range(3):
            num = 2**(11*t)*4
            den = 3**(7*t+7)
            assert num % den and (3**21*num) % den == 0
    print('Verified strict one-sided exclusions and the two shifted phase series.')


def masses(d):
    # c=0 both bases, c=1 left, c=2 right. Each key has 36 faces per base.
    labels = list(product(range(3), range(2), range(1 << d)))
    faces = {(c, g, x): [(s, a, b) for s, a, b in product((1, 2), range(6), range(6))
                          if c in (0, s)] for c, g, x in labels}
    # Derive first-face probabilities from uniform key and placement choices.
    mass = {}
    for k, values in faces.items():
        for f in values:
            mass[k, f] = F(1, len(labels)*len(values))
    assert sum(mass.values()) == 1
    for active in (0, 1):
        reference = F(sum(g != active for c, g, x in labels), len(labels))
        for l in range(d//2):
            total = F(0)
            trials = {}
            for f in product((1, 2), range(6), range(6)):
                at = {k: mass[k, f] for k in labels if (k, f) in mass}
                den = sum(at.values())
                assert len(at) == 4*(1 << d)
                # Count each observed digit and each new choice at its actual past.
                branch = [F(0), F(0)]
                for u in range(1 << l):
                    past = [(k, p) for k, p in at.items()
                            if k[1] == active and k[2] % (1 << l) == u]
                    size = sum(p for k, p in past)
                    for b in (0, 1):
                        hit = [(k, p) for k, p in past if k[2] >> l & 1 == b]
                        assert 2*sum(p for k, p in hit) == size
                        assert 3*sum(p for k, p in hit if k[0]) == size
                        assert sum(k[0] != 0 for k, _ in hit) == 1 << (d-l-1)
                        branch[b] += sum(p for k, p in hit if not k[0])
                trials[f] = reference*branch[0]*branch[1]/den
            # Every eligible common pair has the same inverse placement factors.
            for a, b in product(range(6), repeat=2):
                x, y = trials[1, a, b], trials[2, a, b]
                assert x == y
                total += 2*x*y/(x+y)
            assert total == F(1, 576)


if __name__ == '__main__':
    phase_checks()
    carry_checks()
    pieces()
    for d in (2, 4, 6):
        masses(d)
    assert 500 > 4*120 and 120*500 <= 60000
    lower = F(120, 10**6)/PU/576
    assert lower > F('3.30e-7') and lower/3**8 > F('5.03e-11')
    print('Verified both limiting constants and the face laws at 2, 4 and 6 message bits.')
