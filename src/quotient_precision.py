"""Exact quotient disclosure counts on genuine full-depth anchor families."""

import csv
from collections import Counter
import sys

from compatible_middle import constant
from terminal_cores import minimum

HEADER = ('m', 'k', 'h', 'r', 'front', 'end', 'blocks', 'anchors',
          'trits', 'low_min', 'distributed', 'half_classes', 'half_peak')
SIZES = (52, 60, 76, 100, 220, 440, 880, 1760)


def weight(t):
    a = 0
    while 3**a < 1 << t:
        a += 1
    return a


def compute(m):
    k = weight(m)
    h = (m**m//(k**k*(m-k)**(m-k))).bit_length()-1
    d = 3**k
    v = (d+k*d//(3 << m)) >> h
    r = 0
    while 3**(r+1) <= 2*v+1:
        r += 1
    front, end = (3**r).bit_length()-1, (3**(k-r)).bit_length()-1
    blocks = (end-front)//8
    assert weight(end) == k-r
    # At a block boundary the weight is the least allowed by survival.
    code = {}
    for w in (5, 6):
        values = [constant(x) for x in range(256)
                  if x.bit_count() == w and minimum(x, 8) == (8 if w == 5 else 0)]
        rho = next(i for i in range(w+1) if len(set(x % 3**i for x in values)) == len(values))
        assert rho == w-1
        code[w] = rho, values
    total = classes = peak = 1
    low = distributed = 0
    for t in range(front, front+blocks*8, 8):
        w = weight(t+8)-weight(t)
        rho, values = code[w]
        offset = k-r-weight(t+8)
        used = min(w, max(0, (k-r)//2-offset))
        cells = Counter(x % 3**used for x in values)
        total *= len(values)
        classes *= len(cells)
        peak *= max(cells.values())
        low = max(low, offset+rho)
        distributed += rho
    return m, k, h, r, front, end, blocks, total, k-r, low, distributed, classes, peak


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HEADER)
    for m in SIZES:
        writer.writerow(compute(m))
