"""Check the low-trit construction against true depth and exhibit the lost quotient."""

from fractions import Fraction as F
from itertools import product
from math import ceil, floor

from check_collision_energy import link, minimum
from check_shared import PL, PU, entropy, logs
from matching_depth import block


def example():
    m = 100000
    k = ceil(PL*m)
    assert k == ceil(PU*m)
    h = floor(m*entropy(F(k, m), 1))
    assert h == floor(m*entropy(F(k, m), 0))
    d, a = 3**k, 2**(m+h)
    v = (d+k*d//(3*2**m))//2**h
    r = 0
    while 3**(r+1) <= 2*v+1:
        r += 1
    g = 3**r
    length = 6  # floor(45 M) + ceil(11 M) with M = 1/10
    start = m-16-120*length
    scale = 2**start
    inv = pow(a, -1, d)

    def count(t):
        assert ceil(PL*t) == ceil(PU*t)
        return ceil(PL*t)+8

    # All choices share an admissible earlier word. Its terms cancel exactly.
    assert logs(3)[0]*count(start) > start
    w = k-count(m-16)
    assert w in (2, 3)
    marker = [(1 << (w-1))-1+(1 << (w-1+2*i)) for i in range(3)]
    assert all(minimum(z, 16) == 16 for z in marker)
    assert {((link(z)-link(marker[0]))//3) % 3 for z in marker} == {0, 1, 2}
    seen = set()
    records = [[], []]
    for group, bits in product(range(2), product((0, 1), repeat=length)):
        p, y = marker[0], marker[1+group]
        targets = {}
        for i in range(2*length):
            t = m-16-60*(i+1)
            weight = count(t+60)-count(t)
            assert weight in (37, 38)
            j = p.bit_count()+2
            side = i//length
            passive = int(group != side)
            bit = 0 if passive else bits[i % length]
            s = (-1)**(t+37) % 3
            nxt = (p << 60)+block(weight, 0, 0, False)
            trial = [(y << 60)+block(weight, u, bit, False) for u in range(3)]
            trits = [(link(z)-link(nxt))*(2**t) // 3**j % 3 for z in trial]
            assert sorted(trits) == [0, 1, 2]
            desired = s if passive or bit else 0
            y = trial[trits.index(desired)]
            p = nxt
            targets[j] = (s*bit, desired)
        assert p.bit_count() == y.bit_count() < r
        gap = (link(y)-link(p))*scale*inv % d
        # A common exact quotient would imply a circular distance below G.
        assert g <= gap <= d-g
        val = gap % g
        assert val and val not in seen
        seen.add(val)
        trits = a*val % g
        assert (trits-(link(y)-link(p))*scale) % g == 0
        time = lambda x: [i+start for i in reversed(range(m-start)) if x >> i & 1]
        actual = {}
        for j, (left, right) in enumerate(zip(time(p), time(y))):
            o = ((-1)**right-(-1)**left) % 3
            if j in targets:
                actual[j] = (o, trits//3**j % 3)
            else:
                assert not o
        assert actual == targets
        records[group].append(actual)
    for x, y in product(*records):
        assert all(x[j][0] == y[j][0] or x[j][1] == y[j][1] for j in x)
    assert len(seen) == 128
    print('True-depth relaxed example:', m, k, h, r, len(seen),
          'distinct shifts. All pass low trits, none keeps the high quotient.')


if __name__ == '__main__':
    example()
