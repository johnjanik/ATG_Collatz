"""Local certificates for the logarithmic-depth construction and full-depth bounds.

The long lengths in the construction are symbolic. Test all local carry inputs
and exact rational phase intervals instead of allocating an exponential word.
"""

from fractions import Fraction as F
from itertools import product

from check_collision_energy import link, minimum
from check_increments import read
from check_shared import PL, PU, DL, DU, entropy, logs

EARLY = (439, 251)
LATE = (439, 251, 687, 223, 319, 351)
CONTROL = (511, 6607)
R = F(2**14, 3**9)
Q = R**2
J = F(2**11, 3**7)**2
STEP = J*F(17808, 3**9)


def steer(target, odd, count):
    """Binary expansion approximating a prescribed normalized phase from below."""
    width = STEP*(R if odd else 1)
    total = width/(1-Q)
    assert 0 <= target <= total
    gap = target
    bits = []
    for _ in range(count):
        bit = int(gap >= width)
        bits.append(bit)
        gap = (gap-width*bit)/Q
        assert 0 <= gap <= total
    return bits, gap*Q**count


def phase_checks():
    assert all(w.bit_count() == 7 and minimum(w, 11) == 0 for w in EARLY)
    assert all(w.bit_count() == 7 and minimum(w, 10) == 0 for w in LATE)
    assert link(251)-link(439) == 4
    assert all(w.bit_count() == 9 and minimum(w, 14) == 0 for w in CONTROL)
    assert [link(w) for w in CONTROL] == [19171, 36979]
    assert all([i % 2 for i in range(14) if w >> i & 1] == [i % 2 for i in range(9)]
               for w in CONTROL)
    assert F(1, 2) < Q and 2*Q**2 < 1
    assert 1 < STEP*R/(1-Q) < STEP/(1-Q) < 3
    assert F(2**10, 3**7) < F(1, 2)
    assert max(link(t) for t in LATE)-min(link(t) for t in LATE) < 3**7
    assert F(3, 2*2**16) < F(".000025")
    for n in (64, 95, 128):
        h = n//2-16
        m = 2*3**(18*n+69)-h
        assert pow(2, m+h, 3**(18*n+70)) == 1
        for v, y in product(range(40), range(2)):
            _, gap = steer(F(v, 40), y, n)
            assert gap < F(1, 10000)*F(2, 3*2**h)
    # The tag bound and ratios in the signed test.
    assert F(2, 10000) < F(1, 1000)
    assert F('.03')-F('.001') > F('.001')
    assert F('.10')-F('.001') > 2*(F('.03')+F('.001'))+F('.001')
    assert F('.50')-F('.001') > 2*(F('.10')+F('.03')+F('.002'))+F('.001')
    print('Verified geometric covering, common changes and signed spacing.')


def block(weight, control, bit, early):
    """All times within a 60-bit block are chronological, low bit first."""
    pair = (3, 9) if early else (10, 12)
    return (1 << (weight-3))-1 + (pair[bit] << 36) + (1 << (40+6*control))


def carry_checks():
    assert 37 < 60*PL < 60*PU < 38
    assert 10 < 16*PL < 16*PU < 11
    for w in (2, 3):
        marks = [(1 << (w-1))-1+(1 << (w-1+2*i)) for i in (0, 1)]
        assert all(minimum(z, 16) == 16 for z in marks)
        assert (link(marks[0])-link(marks[1])) % 3 == 0
        assert (link(marks[0])-link(marks[1])) % 9
    assert [link(w) for w in (10, 12, 3, 9)] == [14, 20, 5, 11]
    for w, t, b in product((37, 38), range(3), range(2)):
        x, y = (block(w, t, b, early) for early in (False, True))
        assert link(y)-link(x) == -9*3*2**36
        assert x.bit_count() == y.bit_count() == w
        assert minimum(x, 60) == minimum(y, 60) == (60 if w == 37 else 0)
    checked = 0
    for phase, carry in product(range(18), range(27)):
        # The factor 2^phase ranges over the units modulo 27.
        u = 2**phase
        sigma = u*2**37 % 3
        controls = {}
        for t in range(3):
            h = carry+u*(2**(40+6*t)-2**40)
            assert (h-carry) % 9 == 0
            controls[h//9 % 3] = t
        assert set(controls) == {0, 1, 2}
        for role, b in [(0, 0), (0, 1), (1, 0)]:
            t = controls[sigma if role else 0]
            for early in (False, True):
                # Direct three-trit suffix calculation for this slot.
                prev, cur = (3, (3, 9)[b]) if early else (10, (10, 12)[b])
                low = u*(2**(40+6*t)-2**40)
                z = carry+low+3*u*2**36*(link(cur)-link(prev))
                assert z % 9 == carry % 9
                assert z//9 % 3 == (sigma if b or role else 0)
                checked += 1
    print('Verified', checked, 'local branches over all phases and incoming residues.')


def rates():
    # The intercept and rate pairs are certified in check_parity_residence.
    data = {f: (F(b, 10**9), F(lam, 10**9))
            for height, f, _, _, _, b, _, lam, *_ in read('parity_residence') if height == 520}
    assert DL*10**6 > 949950
    for f, cap, left in [(10, '3.679', '24.600'), (40, '4.992', '23.287'),
                         (100, '7.845', '20.434'), (200, '13.377', '14.902'),
                         (300, '19.863', '8.416'), (410, '28.042', '.237')]:
        a = 949949//(520+f)
        b, lam = data[f]
        assert a*(520+f) < 949950
        price = (f+F('84.3705')+lam*949950*b)/(1+lam*a)
        assert price < F(cap)
        assert F('28.2795')-F(cap) >= F(left)
        print('Remaining bits', f, 'runs', a, 'late cap', cap, 'required earlier', left)
    assert logs(F(3))[0] > F('1.58')


def masks():
    """Certify the simultaneous list thresholds, including all height costs."""
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    prefix = 949400
    gap = (1-DL)*10**6
    assert 10**6-gap-520 > prefix
    assert 19*(gap-80) < prefix
    assert 18*(gap+510) < prefix
    assert F('28.2795')-54*F('.076') >= F('24.175')
    assert prefix-(gap+510) > 898800
    data = {(height, f): (F(b, 10**9), F(lam, 10**9))
            for height, f, _, _, _, b, _, lam, *_ in read('parity_residence')}
    for f, row, cap, need in [
            (10, (520, 10), '.076', '28.203'),
            (100, (520, 100), '1.381', '26.898'),
            (410, (520, 410), '13.424', '14.855'),
            (520, (520, 500), '20.235', '8.044'),
            (600, (0, 600), '25.961', '2.318'),
            (625, (0, 600), '27.881', '.398')]:
        runs = 898800//f
        b, lam = data[row]
        t = (f+F('84.3705')+lam*prefix*b)/(1+lam*runs)
        # Choose an intermediate exponent strictly below the claimed bound.
        u = (t+F(cap))/2
        assert t < u < F(cap) and runs*f <= 898800
        assert (1+lam*runs)*u-f-lam*prefix*b > F('84.3705')
        assert F('28.2795')-F(cap) >= F(need)
        print('Mask deficit', f, 'parts', runs, 'residual', cap, 'common gain', need)


if __name__ == '__main__':
    phase_checks()
    carry_checks()
    rates()
    masks()
