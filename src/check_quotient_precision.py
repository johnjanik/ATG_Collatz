"""Full-word quotient checks, symbolic local collisions, and projection margins."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from check_collision_energy import link, minimum
from check_increments import read
from check_shared import PL, PU, entropy, logs


def marginals():
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    d = entropy(PL, 0)
    assert -logs(1-PU)[0] < F('1.439')
    j, cap = F('50044.48'), F('125.15')
    h, t = 10**6-j, F('40.77')
    base = h+724+t-100
    echarge = (9*F('1.439')-8-F('.4'))*520
    ends = 2*(9*d-8)*j+echarge-43380
    extra = 441700-43380+553+(9*d-8)*j+echarge
    first = base-8*(j+520)-441700-ends-1106-cap
    single = base-6-(10*d*j+4)-11*520-extra
    # Use the rounded eight-bit front count from the previously certified table.
    row = next(read('quotient_grids'))
    assert row[:4] == (2, 0, 8, 0)
    pair = row[7]-14*520-extra-100-2*cap-t
    assert first > 89177 and single > 40746 and pair > 485
    assert 10**6*entropy(F(28, 10**6), 0) < 480
    print('Certified list margins above 89177, 40746 and 485, and the Hamming budget.')


def catalog():
    pieces = {}
    for k in (5, 6):
        pieces[k] = []
        for ones in combinations(range(8), k):
            mask = sum(1 << i for i in ones)
            if minimum(mask, 8) == (8 if k == 5 else 0):
                pieces[k].append(mask)
        assert len(pieces[k]) == (7 if k == 5 else 12)
    return pieces


def direct(row, sets, weights):
    m, k, h, r, front, end, count, number, width, low, thin, size, peak = row
    u = front+8*count
    # Fix the front, last incomplete block and tail by putting their ones first.
    literal = ((1 << weights[front])-1
               + (((1 << (weights[end]-weights[u]))-1) << u)
               + (((1 << (k-weights[end]))-1) << end))
    inv = pow(2**(m+h), -1, 3**k)
    zset, short, mask, half, residues = set(), set(), set(), Counter(), set()
    for block in product(*sets):
        x = literal+sum(a << (front+8*i) for i, a in enumerate(block))
        assert x.bit_count() == k and minimum(x, m) == 0
        z, nu = divmod(link(x)*inv % 3**k, 3**r)
        residues.add(nu)
        zset.add(z % 3**low)
        short.add(z % 3**(low-1))
        half[z % 3**(width//2)] += 1
        mask.add(tuple(z//3**(width-weights[front+8*i+8]) % 3**(a.bit_count()-1)
                       for i, a in enumerate(block)))
    assert len(residues) == 1
    assert len(short) < number == len(zset) == len(mask)
    assert len(half) == size and max(half.values()) == peak
    print('Checked', number, 'whole words at length', m, 'against all four disclosures.')


def check(row, pieces):
    m, k, h, r, f, v, n, total, width, low, thin, cells, peak = row
    assert 3**(k-1) < 2**m <= 3**k
    den = k**k*(m-k)**(m-k)
    assert 2**h*den <= m**m < 2**(h+1)*den
    V = (3**k+k*3**k//(3*2**m))//(2**h)
    assert 3**r <= 2*V+1 < 3**(r+1)
    assert width == k-r and 2**f <= 3**r < 2**(f+1) and 2**v <= 3**width < 2**(v+1)
    assert n*8 <= v-f < (n+1)*8
    weights, p, ones = [], 1, 0
    for t in range(m+1):
        if p < 2**t:
            p *= 3
            ones += 1
        weights.append(ones)
    assert weights[v] == width and weights[m] == k
    masks, groups, tops, ranks, lists = [], [], [], [], []
    for u in range(f, f+8*n, 8):
        w = weights[u+8]-weights[u]
        options = pieces[w]
        lists.append(options)
        # In full word units, locate the first trit distinguishing each pair.
        arr = [3**(width-weights[u+8])*2**u*link(x) for x in options]
        def val(x):
            t = 0
            while x % 3 == 0:
                x //= 3
                t += 1
            return t
        splits = [1+val(a-b) for a, b in combinations(arr, 2)]
        ranks.append(max(splits))
        assert max(splits) == width-weights[u]-1
        masks.extend(range(width-weights[u+8], max(splits)))
        classes = Counter(a % 3**(width//2) for a in arr)
        groups.append(len(classes))
        tops.append(max(classes.values()))
    assert (prod(map(len, lists)), max(ranks), len(set(masks)), prod(groups), prod(tops)) == (
        total, low, thin, cells, peak)
    if m <= 60:
        direct(row, lists, weights)


if __name__ == '__main__':
    marginals()
    pieces = catalog()
    for row in read('quotient_precision'):
        check(row, pieces)
    print('Verified all local ranks and multiplicity products.')
