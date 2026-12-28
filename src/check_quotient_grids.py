"""Independent integer checks of the grid moment and both terminal counts."""

import csv
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, prod
from pathlib import Path

from check_shared import PL, PU, entropy, logs
from quotient_grids import CASES, moment

DATA = Path(__file__).resolve().parents[1] / 'data'


def inverse_weights(bits, tilt):
    """Decode all parity words by their whole links, with integer weights."""
    n = 1 << bits
    out = [0]*n
    for mask in range(n):
        link = sum((3**(mask >> (i+1)).bit_count()) << i
                   for i in range(bits) if mask >> i & 1)
        k = mask.bit_count()
        index = -link*pow(3**k, -1, n) % n
        assert not out[index]
        out[index] = (1000+tilt)**k*(1000-tilt)**(bits-k)
    assert sum(out) == n*1000**bits
    return out


def cyclic_moment(bits, tilt, columns):
    """All ordered pairs of shifts. Cyclic convolution by carry-free packing."""
    f = inverse_weights(bits, tilt)
    n = len(f)
    width = (n*max(f)**3).bit_length()+1
    mask = (1 << width)-1
    modulus = (1 << (width*n))-1
    poly = sum(x << (i*width) for i, x in enumerate(f))
    total = 0
    for a in range(n):
        rev = sum(f[-i]*f[(a-i) % n] << (i*width) for i in range(n))
        vec = (rev*poly) % modulus
        for _ in range(n):
            total += (vec & mask)**columns
            vec >>= width
    return F(total, n*n*(n*1000**(3*bits))**columns)


def tilted_arrays():
    """Check a full small array with different odd multipliers and shifts."""
    bits, tilt, q = 2, 151, 3
    f = inverse_weights(bits, tilt)
    n = len(f)
    sums = []
    for rows in product(range(n), repeat=3):
        # Each column also allows different affine changes in all three cells.
        values = []
        for j in range(q):
            values.append(sum(prod(f[((2*i*j+1)*(r+(1+2*i)*y)+i*i+j*i) % n]
                                   for i, r in enumerate(rows)) for y in range(n)))
        sums.append(prod(values))
    assert F(sum(sums), n**(3+q)*1000**(3*q*bits)) <= moment(bits, tilt, q)
    for b in (2, 3):
        f = inverse_weights(b, tilt)
        n = len(f)
        target = moment(b, tilt, q)
        for s, t in product(range(1, n, 2), repeat=2):
            total = sum(sum(f[y]*f[(i+s*y) % n]*f[(j+t*y) % n]
                            for y in range(n))**q for i, j in product(range(n), repeat=2))
            value = F(total, n*n*(n*1000**(3*b))**q)
            assert value <= target
            if s == t == 1:
                assert value == target


def fifth_upper(x):
    den = 10**18
    a, b = 0, den
    assert 0 < x < 1
    while b-a > 1:
        mid = (a+b)//2
        if mid**5*x.denominator >= x.numerator*den**5:
            b = mid
        else:
            a = mid
    return F(b, den)


def power_two_upper(n, d):
    """Upper rational endpoint of 2^(n/d) by integer powering."""
    scale = 10**16
    a, b = 0, scale << (n//d+1)
    target = scale**d << n
    while b-a > 1:
        mid = (a+b)//2
        if mid**d >= target:
            b = mid
        else:
            a = mid
    return F(b, scale)


def both_ends():
    terms = []
    for j in range(4, 65):
        x = comb(j-1, 3)*PU**4*(1-PL)**(j-4)
        terms.append(x*fifth_upper(x)*power_two_upper(2*j, 25))
    assert (1-PL)*F(64, 61)*power_two_upper(2, 25) < F(1, 2)
    assert logs(sum(terms)+terms[-1])[1] < -F('.04786')
    assert F('.08')*2*F('50044.46')+F('.04786')*15786-43380/F(5)-F('84.3705') > 2
    # Additional cost of keeping the last pieces after recording the front.
    j = F('50044.48')
    cost = (9*entropy(PL, 1)-8)*j+(9*F('1.439')-8-F('.4'))*520+553
    joint = 9021-21100+43380-cost
    assert joint > 877 and joint-100 > 770
    assert joint-100-2*F('125.15') > 525
    assert 10**6*entropy(F(30, 10**6), 1) < 495
    print('Verified simultaneous end records and the joint recurrence margins.')


def renewal():
    """Upper bound the sum of pi(b)^(6/5), including the infinite tail."""
    terms = []
    for j in range(4, 65):
        x = comb(j-1, 3)*PU**4*(1-PL)**(j-4)
        terms.append(x*fifth_upper(x))
    assert (1-PL)*F(64, 61) < F(1, 2)
    assert logs(sum(terms)+terms[-1])[1] < -F('.5462')
    assert 50044*PL/4 > 7893
    assert 7893*F('.5462')-21100/F(5)-F('84.3705') > 6
    assert 6*F('125.15')+F('14.9705')+F('42.5')-724 == F('84.3705')
    assert 724-5*F('125.15')-F('14.9705')-F('42.5') > F('40.77')
    assert 16*F('40.77')-F('.1') > 652
    assert 10**6-2*F('50044.48')-F('125.15')-F('84.3705')+F('40.77') > 899742


def replacement_energy():
    """Every 4 by 4 leaf relation, two equally likely choices at each of two levels."""
    # Scale all fourth moments by 4^4. At each level the squared differences
    # compare fresh alternatives with the unrestricted replacement count.
    pairs = list(product(range(4), repeat=2))
    for mask in range(1 << 16):
        adj = [(mask >> (4*i)) & 15 for i in range(4)]
        first = [0]*4
        last = [0]*4
        initial = middle = 0
        for x, y in pairs:
            root = adj[x] >> y & 1
            paths = [0]*4
            for u in range(4):
                if adj[u] >> y & 1:
                    common = adj[x] & adj[u]
                    paths[u & 2] += (common & 3).bit_count()
                    paths[(u & 2)+1] += (common >> 2).bit_count()
            total = sum(paths)
            local = paths[(x & 2)+(y >> 1)]
            initial += root*total
            middle += 4*root*local
            for cell in range(4):
                first[cell] += (4*paths[cell]-total)**2
                u = (x & 2)+(cell >> 1)
                v = (y & 2)+(cell & 1)
                path = (adj[u] >> y) & (adj[x] >> v) & (adj[u] >> v) & 1
                last[cell] += (4*path-local)**2
        final = 16*mask.bit_count()
        assert mask.bit_count()**4 <= 256*initial
        assert initial <= middle <= final
        # Lemma 12 with lambda = 1/2, local cost 16 times the energy increment.
        assert max(first) <= 256*(middle-initial)
        assert max(last) <= 16*(final-middle)
    print('Verified both replacement steps on all 65,536 four-by-four leaf relations.')


def verify():
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    d_lo, d_hi = entropy(PU, 1), entropy(PL, 0)
    assert F('50044.46') < 10**6*(1-d_hi) < 10**6*(1-d_lo) < F('50044.48')
    assert -logs(1-PU)[0] < F('1.439')
    with (DATA/'quotient_grids.csv').open() as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 2*len(CASES)
    for row, (spec, tail) in zip(rows, product(CASES, range(2))):
        n, omitted, bits, front, back = spec
        tilt = (front, back)[tail]
        assert [int(row[k]) for k in list(row)[:5]] == [n, omitted, bits, tail, tilt]
        value = cyclic_moment(bits, tilt, n+1)
        assert value == moment(bits, tilt, n+1)
        if bits == 1:
            u = F(tilt, 1000)
            assert 4*value == (1+3*u*u)**(n+1)+3*(1-u*u)**(n+1)
        rate = F(int(row['log_rate_1e9']), 10**9)
        assert rate >= logs(value)[1]/bits > rate-F(1, 10**9)
        u = F(tilt, 1000)
        plus, minus = logs(1+u), logs(1-u)
        active = 3+3*n
        count = 9+3*n-omitted
        for e in ((0, 520) if tail else (0,)):
            for j in (F('50044.46'), F('50044.48')):
                b = j+e
                cost = (6-omitted)*(j*d_hi-e*logs(1-PU)[0])
                cost += b*(n+3+rate)+2*n*(2+e)+2*active*plus[1]
                cost -= active*((j*PL)*plus[0]+(b-j*PL)*minus[0])
                if tail:
                    cost += (count-1)*(520-e)
                assert cost < int(row['array_cost_upper'])
                frequency = 10**6*d_lo+724+n*F('40.77')-6-omitted*F('125.15')-cost
                assert frequency > int(row['frequency_lower'])
                if not omitted:
                    assert frequency-420600-(count-1)*(1-tail)*520 > int(row['keys_lower'])
                if n == 2:
                    assert int(row['keys_lower']) > (5300 if tail else 9000)
                if n == 18 and bits == 8 and not tail:
                    assert int(row['frequency_lower']) > 4500
    print('Verified all', len(rows), 'frequency bounds by integer cyclic convolution.')


if __name__ == '__main__':
    tilted_arrays()
    renewal()
    both_ends()
    replacement_energy()
    verify()
