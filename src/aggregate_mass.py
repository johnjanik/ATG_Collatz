"""Count three complete paths in the reduced graphs under the original weights.

All arithmetic is integral or rational until the last rounding. Each of the
72 bits represents a (rank, sign, carry) test. An intersection with the
first mask has at most one bit per rank, including when both references
pass several tests. Zero in the inverse threshold column denotes t -> 0+.
"""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import product
from math import lcm
import sys

from matched_carries import LINES, catalog, line, reading, times
from partner_witness import CASE
from quotient_faces import bins
from reference_ratios import misses, pool_types

DEN = (20, 100, 0)
LENGTHS = (1, 2, 4, 8, 12)
KEY = ('line', 'withheld', 'inverse_t')
FIELDS = ('core', 'type_i', 'type_ii', 'core_ge2', 'type_i_ge2', 'type_ii_ge2',
          'core_ranks', 'type_i_ranks', 'type_ii_ranks', 'same_bin_core',
          'both_predict', 'both_predict_ge2', 'both_predict_ranks')
UNIT = 10**12


def bit(j, s, c):
    return 1 << (6*j + 3*(s-1) + c)


def passes(a, b, inv):
    return bool(a) and (not inv or a*inv >= b)


def tests(paths, counts, inv):
    """For each bin compute the miss gates under the full reference law."""
    rows = tuple(paths)
    active = {}
    for z in range(9):
        w = {i: counts[i][z] for i in rows}
        size = sum(w.values())
        if not size:
            continue
        # First test all prefix cuts, including the last one.
        reach = {i for i in rows if w[i]}
        branches = []
        for cut in range(13):
            groups = defaultdict(list)
            for i in rows:
                groups[paths[i][:cut]].append(i)
            level = []
            for ids in groups.values():
                mass = sum(w[i] for i in ids)
                if not passes(len(rows)*mass, len(ids)*size, inv):
                    reach.difference_update(ids)
                level.append((ids, mass))
            branches.append(level)
        first = whole = 0
        stable = Counter()
        for j, s, c in product(range(12), (1, 2), range(3)):
            b = bit(j, s, c)
            no = {i for i in rows if misses(paths[i][j], s, c)}
            fail = sum(w[i] for i in no)
            if not fail:
                whole |= b
            if passes(fail, size, inv):
                first |= b
                ok = reach & no
                for level in branches[:j+1]:
                    for ids, mass in level:
                        if mass and not passes(sum(w[i] for i in ids if i in no), mass, inv):
                            ok.difference_update(ids)
                for i in ok:
                    stable[i] |= b
        active[z] = (size, reach, first, whole, stable)
    return active


def pure(paths, length):
    masks = Counter()
    for j in range(12):
        groups = defaultdict(list)
        for i, path in paths.items():
            groups[path[:max(0, j+1-length)]].append(i)
        for ids in groups.values():
            for s, c in product((1, 2), range(3)):
                if all(not misses(paths[i][j], s, c) for i in ids):
                    for i in ids:
                        masks[i] |= bit(j, s, c)
    return masks


def first_masks(pool, wt, paths, past, side, base, needed):
    """Actual first path, with both the detailed and shortened split tests."""
    out = Counter()
    for j in range(12):
        s = side*(-1)**past[base][j] % 3
        if not (needed >> (6*j+3*(s-1))) & 7:
            continue
        nodes = defaultdict(list)
        for i in pool:
            nodes[past[i][:j]].append(i)
        fine = []
        for prefix, ids in nodes.items():
            a = sum(wt[i] for i in ids if paths[i][j][0] == 0)
            n = sum(wt[i] for i in ids)
            c, = {(paths[i][j][1]-paths[i][j][0]) % 3 for i in ids}
            fine.append((prefix, ids, n, c, min(a, n-a), F(a*(n-a), n)))
        for length in LENGTHS:
            groups = defaultdict(list)
            for k, row in enumerate(fine):
                groups[row[0][:max(0, j+1-length)]].append(k)
            for idx in groups.values():
                carries = {fine[k][3] for k in idx if fine[k][4]}
                if len(carries) != 1:
                    continue
                flag = bit(j, s, carries.pop())
                if not needed & flag:
                    continue
                dx = sum(fine[k][5] for k in idx)/sum(fine[k][2] for k in idx)
                for k in idx:
                    _, ids, n, _, low, _ = fine[k]
                    for inv in DEN:
                        if passes(low, n, inv) and passes(dx.numerator, dx.denominator, inv):
                            for i in ids:
                                out[length, inv, i] |= flag
    return out


def path_counts(left, post, counts, hit, den):
    """Return the numerators, including the 1/Pr(zeta|K) change of law."""
    # Combine the first draws for which the bin is no longer needed.
    first = Counter()
    for (mask, z), val in left.items():
        first[mask] += val
    result = [0]*len(FIELDS)
    for z, (size, reach, _, whole, stable) in post.items():
        middle = Counter()
        for i in reach:
            mask = hit[i]
            if not mask:
                continue
            for k in reach:
                if k != i:
                    middle[mask, mask & whole, mask & stable[k], mask & hit[k]] += (
                        counts[i][z]*counts[k][z])
        sums = [0]*len(FIELDS)
        for masks, val in middle.items():
            for b, x in first.items():
                if not b & masks[0]:
                    continue
                for h, mask in enumerate(masks[:3]):
                    n = (b & mask).bit_count()
                    sums[h] += x*val*(n > 0)
                    sums[3+h] += x*val*(n > 1)
                    sums[6+h] += x*val*n
                sums[9] += left[b, z]*val
                q = (b & masks[3]).bit_count()
                sums[10] += x*val*(q > 0)
                sums[11] += x*val*(q > 1)
                sums[12] += x*val*q
        for k, total in enumerate(sums):
            result[k] += F(total, den*size)
    return result


def run(index, example):
    words, graph = line(example, catalog())
    faces = bins(example[0])
    masks = [sum(1 << i for i, v in enumerate(faces) if v == z) for z in range(9)]
    pivot = example[2].index(1)
    past = {i: tuple(times(row[pivot])) for i, row in words.items()}
    edges = sum(map(len, graph.values()))
    results = Counter()
    for base, row in graph.items():
        d = lcm(*(mask.bit_count() for mask in row.values()))
        wt = {i: d//mask.bit_count() for i, mask in row.items()}
        counts = {i: tuple((mask & mz).bit_count()*wt[i] for mz in masks)
                  for i, mask in row.items()}
        assert all(sum(x) == d for x in counts.values())
        paths = {i: tuple((o, q) for _, o, q in reading(
            words[base][pivot], words[i][pivot], 1 if i > base else -1, abs(i-base)))[:12]
                 for i in row}
        hits = {length: pure(paths, length) for length in LENGTHS}
        needed = 0
        for mask in hits[1].values():
            needed |= mask
        post = {inv: tests(paths, counts, inv) for inv in DEN}
        left = defaultdict(Counter)
        for (side, pool), mult in pool_types(row, base).items():
            mask = (1 << len(faces))-1
            for i, edge in row.items():
                if side*(i-base) > 0:
                    mask &= edge if i in pool else ~edge
            assert mask.bit_count() == mult
            zcounts = tuple((mask & mz).bit_count() for mz in masks)
            split = first_masks(pool, wt, paths, past, side, base, needed)
            for (length, inv, i), flags in split.items():
                for z, num in enumerate(zcounts):
                    if num and flags & post[inv][z][2]:
                        left[length, inv][flags & post[inv][z][2], z] += num*wt[i]
        for length, inv in product(LENGTHS, DEN):
            vals = path_counts(left[length, inv], post[inv], counts, hits[length],
                               edges*len(row)*d*d)
            for k, value in enumerate(vals):
                results[length, inv, k] += value
    for length, inv in product(LENGTHS, DEN):
        v = [results[length, inv, k] for k in range(len(FIELDS))]
        assert 0 <= v[1] <= v[0] <= 1 and 0 <= v[2] <= v[0] and 0 <= v[9] <= v[0]
        assert v[6] >= v[7] + v[8] and v[6] >= v[12] + v[8]
        assert v[0] >= v[10] >= v[11] and v[12] >= v[10]+v[11]
        for i in range(3):
            assert v[i] + v[3+i] <= v[6+i] <= v[i]+11*v[3+i]
        yield (index, length, inv, *(round(x*UNIT) for x in v))


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(KEY+FIELDS)
    for i, example in enumerate(LINES+(CASE,), 1):
        writer.writerows(run(i, example))
        sys.stdout.flush()
