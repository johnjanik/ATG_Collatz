"""Exact entropy-depth bin capacities at length 52.

This check covers every surviving word with W(31)=20 and total weight 33.
The prefix and suffix checks compose, so no large Cartesian product is stored.
"""

from array import array
from collections import Counter
from fractions import Fraction
from itertools import product

from check_collision_energy import link, minimum
from check_shared import entropy
from check_stride import CUTS, pieces

M, K, H = 52, 33, 49
D, A, G = 3**K, 1 << (M+H), 9
PW = tuple(3**i for i in range(K+1))
WITNESSES = ((1489857367698343, 1), (3314123299038875, 5), (2858056816203743, 4))


def links(start, ones, end, goal):
    """Increment the local link only at ones, testing every prefix exactly."""
    def visit(i, t, c):
        if PW[t] < 1 << i or t+end-i < goal:
            return
        if t == goal:
            if PW[t] >= 1 << end:  # all remaining bits are zero
                yield c
            return
        if t+end-i > goal:
            yield from visit(i+1, t, c)
        yield from visit(i+1, t+1, 3*c+(1 << (i-start)))

    return visit(start, ones, 0)


def paths(start, ones, end, goal):
    """Independent count of the admissible pieces by height."""
    n = Counter({ones: 1})
    for i in range(start+1, end+1):
        n = Counter({t: n[t]+n[t-1] for t in range(ones, goal+1) if PW[t] >= 1 << i})
    return n[goal]


def check_depth():
    assert PW[K-1] < 1 << M < PW[K]
    assert all(H < M*entropy(Fraction(K, M), i) < H+1 for i in (0, 1))
    v = (D+K*D//(3 << M)) >> H
    assert v == 9 and G <= 2*v+1 < 3*G
    inv = pow(A, -1, D)
    scale = (inv << 31) % PW[13]

    def low(c):
        return c*scale % PW[13]//G

    # Each residue enters one bucket. Comparing inside every bucket
    # detects collisions exactly while keeping peak memory modest.
    buckets = [array('I') for _ in range(4096)]
    assert buckets[0].itemsize >= 4 and PW[20] < 2**32
    for c in links(0, 0, 31, 20):
        r = c % PW[20]
        buckets[r % len(buckets)].append(r)
    assert all(len(set(b)) == len(b) for b in buckets)
    prefix = sum(map(len, buckets))
    assert prefix == paths(0, 0, 31, 20) == 5936673
    counts = Counter(map(low, links(31, 20, M, K)))
    suffix = sum(counts.values())
    assert suffix == paths(31, 20, M, K) == 18848
    assert Counter(counts.values()) == {1: 17135, 2: 816, 3: 27}
    assert prefix*suffix == 111894412704

    # Whole Collatz trajectories attain the bound of three at the same z.
    for x, rem in WITNESSES:
        value, w = x, 0
        for i in range(M):
            w |= (value & 1) << i
            value = (3*value+1)//2 if value & 1 else value//2
        assert w.bit_count() == K and (w % (1 << 31)).bit_count() == 20
        assert minimum(w, M) == 0 and value*(1 << M) == D*x+link(w)
        assert divmod(link(w)*inv % D, G) == (530811401600430, rem)

    # The stricter five-piece profile. Check survival and the cut
    # hypotheses for each local choice at its prescribed starting height.
    lists = [list(pieces(*cut)) for cut in CUTS]
    assert list(map(len, lists)) == [2, 7, 11433, 30, 30]
    n = k = 0
    for (size, wt, loc), options in zip(CUTS, lists):
        assert all(PW[k+(w % (1 << loc)).bit_count()] >= 1 << (n+loc)
                   for w in options)
        n, k = n+size, k+wt
    assert (n, k) == (M, K)
    u = {link(x+(y << 4)+(w << 11)) % PW[20] for x, y, w in product(*lists[:3])}
    t = {low(link(x+(y << 11))) for x, y in product(*lists[3:])}
    assert len(u) == 160062 and len(t) == 900 and len(u)*len(t) == 144055800
    print('Verified exact bin maxima of 1 and 3 at entropy depth, including three trajectories.')


if __name__ == '__main__':
    check_depth()
