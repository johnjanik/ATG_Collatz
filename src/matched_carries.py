"""Compare the two parts of the carry count on whole terminal lines."""

from collections import Counter, defaultdict
import csv
from itertools import combinations, product
from math import lcm, log2
import sys

from divisor_lists import histogram
from rectangle_pairs import lists, stable
from stride import G, INV, MOD, WIDTH, catalog
from triple_carries import EXAMPLES, times, reading

# First coordinate of the generating triple, or second for (3,1,1),
# is the unit used to parameterize the line. Include every realization
# in the common arc, without imposing an extra choice of end bits.
MIXED = ((3326023949, 3327589418, 3327869738, 3328229230, 3328283084, 3328912195),
         (3401309354, 3409999061, 3468532205), (1, 1, 1),
         (0, -25165215, -75359052, -60659253, -64347264))
LINES = (EXAMPLES[1], EXAMPLES[2], MIXED)
LENGTHS = (1, 2, 3, 4, 5, 6, 8, 12)
LEVELS = (0, 1, 2, 3)  # delta in tenths, zero means exact tests
COLUMNS = ('line', 'length', 'tenths', 'layers', 'keys', 'pairs', 'comparisons',
           'incidences', 'pivot', 'early', 'joint', 'lost', 'partial', 'unmatched',
           'minority', 'separate_product', 'concentrated', 'persistent')


def cells(six, rows):
    xs, ys, _, rs, cs = lists()
    tails = [(r*3**6 << 31)+(c << 42) for r, c in product(rs, cs)]
    initial = {(a, b): [((a*3**30+(b << 4)*3**25+w)*INV+six[0]*3**13) % G for w in tails]
               for a, b in product(xs, ys)}
    faces = {}
    for n, row in rows.items():
        lo = (six[0]-min(row+six))*3**13
        hi = G-(max(row+six)-six[0])*3**13
        table = {z: stable(sum(1 << i for i, u in enumerate(seq) if lo <= u < hi), 6, 6)
                 for z, seq in initial.items()}
        pair = [table[xs[0], y] & table[xs[1], y] for y in ys]
        faces[n] = sum((a & b) << (900*j) for j, (a, b) in enumerate(combinations(pair, 2)))
    return faces


def excluded(six):
    # Shared signed sums classified by coefficient total. Query the resulting
    # forbidden sets for each linear form in the two scalar positions.
    signed = set()
    for a in product((-1, 0, 1), repeat=6):
        signed.add((sum(a), sum(u*v for u, v in zip(a, six)), any(a)))
    return signed


def edges(six, p, v, rows, faces):
    bad = defaultdict(set)
    shared = defaultdict(set)
    for k, t, nz in excluded(six):
        shared[k, nz].add(t)
    for a in product((-1, 0, 1), repeat=6):
        x, y = sum(t*w for t, w in zip(a, v)), sum(t*w for t, w in zip(a[3:], v))
        c = sum(t*w for t, w in zip(a, p+p))
        for nz in (False, True):
            if nz or y or any(t+w for t, w in zip(a, a[3:])):
                bad[x, y].update(-c-u for u in shared[-sum(a), nz])
    graph = defaultdict(dict)
    for i, j in combinations(sorted(rows), 2):
        mask = faces[i] & faces[j]
        if mask and len(set(six+rows[i]+rows[j])) == 12:
            if not any(x*i+y*j in forbidden for (x, y), forbidden in bad.items()):
                graph[i][j] = graph[j][i] = mask
    return graph


def line(example, pool):
    six, p, v, _ = example
    pivot = v.index(1)
    rows = {}
    for ph in pool:
        t = (ph-p[pivot]+MOD//2) % MOD-MOD//2
        z = tuple(a+t*w for a, w in zip(p, v))
        if (max(z+six)-min(z+six) < WIDTH and tuple(sorted(z)) == z
                and all(x % MOD in pool for x in z)):
            rows[t] = z
    faces = cells(six, rows)
    graph = edges(six, p, v, rows, faces)
    words = {i: tuple(pool[x % MOD] for x in row) for i, row in rows.items()}
    return words, graph


def entropy_cost(a, b):
    if not a*b:
        return 0.0
    return a*log2((a+b)/a)+b*log2((a+b)/b)


def branch(ids, y, wt, j):
    sums = Counter()
    for u in ids:
        sums[y[u][j][0]] += wt[u]
    a = sums[0]
    return a, sum(sums.values())-a


def score(candidates, y, wt, past, s, j, unit, out):
    """One face pattern, orientation and rank. All ratios are tested as integers."""
    # Index each detailed choice by its two pivot masses and its subgroups.
    pivots = defaultdict(list)
    for u in candidates:
        pivots[past[u, j][0]].append(u)
    choices = []
    for prefix, ids in pivots.items():
        a, b = branch(ids, y, wt, j)
        if not a*b:
            continue
        cells_at_node = defaultdict(list)
        for u in ids:
            cells_at_node[past[u, j]].append(u)
        child = {u: branch(vs, y, wt, j) for u, vs in cells_at_node.items()}
        first = ids[0]
        carry = (y[first][j][1]-y[first][j][0]) % 3
        assert {(y[u][j][1]-y[u][j][0]) % 3 for u in ids} == {carry}
        choices.append((first, carry, a, b, child))
    if not choices:
        return
    # The pivot prefix tags the incoming carry, and hence the allowed
    # reference cells. Reference faces sum to one for each partner.
    alive = {(n, d): set(y) for n in range(len(choices)) for d in LEVELS}
    for length in range(1, max(LENGTHS)+1):
        cut = max(0, j-length+1)
        prefixes = {u: y[u][:cut] for u in y}
        reference = defaultdict(Counter)
        for u, path in y.items():
            reference[prefixes[u]][path[j]] += 1
        q = {}
        peak = {}
        for pr, hist in reference.items():
            folded = Counter()
            for (o, d), num in hist.items():
                folded[(o+d) % 3] += num
            peak[pr] = (max(folded.values()), sum(hist.values()))
            q[pr] = [hist[0, (c+s) % 3]+hist[s, c] for c in range(3)]
        # Merge minority masses at the beginning of the hidden block.
        piv, all3 = defaultdict(Counter), defaultdict(Counter)
        for u, c, a, b, child in choices:
            piv[past[u, cut][0]][c] += min(a, b)
            for k, (e, f) in child.items():
                all3[trim(k, cut, j)][c] += min(e, f)
        for n, (u, c, a, b, child) in enumerate(choices):
            prev = piv[past[u, cut][0]]
            branch_bits = entropy_cost(a, b)
            sub = [(all3[trim(k, cut, j)], entropy_cost(e, f))
                   for k, (e, f) in child.items() if e*f]
            residual = sum(cost for _, cost in sub)
            info = max(0., branch_bits-residual)
            tv = sum(abs(e*b-f*a) for e, f in child.values())/(2*a*b)
            mixed = bool(sub) and any(e*b != f*a for e, f in child.values())
            pk, den = peak[prefixes[u]]
            for pr in reference:
                counts = q[pr]
                hits = counts[c]
                size = peak[pr][1]
                num = sum(v*counts[t] for t, v in prev.items())
                total = size*sum(prev.values())
                for tenths in LEVELS:
                    threshold = 10-tenths
                    if 10*num < threshold*total or 10*pk >= threshold*den:
                        alive[n, tenths].difference_update(t for t, w in prefixes.items() if w == pr)
                    if length not in LENGTHS:
                        continue
                    row = out[length, tenths]
                    if 10*prev[c] >= threshold*sum(prev.values()) and 10*hits >= threshold*size:
                        row['separate_product'] += unit*size*min(a, b)
                    if 10*num < threshold*total:
                        continue
                    row['concentrated'] += unit*size*min(a, b)
                    if 10*pk >= threshold*den or not hits:
                        continue
                    accepted = sum(cost for grp, cost in sub if
                                   10*sum(v*counts[t] for t, v in grp.items())
                                   >= threshold*size*sum(grp.values()))
                    mass = unit*hits
                    row['pivot'] += mass*branch_bits
                    row['early'] += mass*info
                    row['joint'] += mass*accepted
                    row['lost'] += mass*(residual-accepted)
                    row['partial'] += mass*branch_bits*mixed
                    row['unmatched'] += mass*tv*branch_bits
                    row['minority'] += mass*min(a, b)
            if length in LENGTHS:
                for d in LEVELS:
                    for t in alive[n, d]:
                        o, digit = y[t][j]
                        if (o, digit) in ((0, (c+s) % 3), (s, c)):
                            out[length, d]['persistent'] += unit*branch_bits


def trim(key, cut, rank):
    return tuple(t[:len(t)+cut-rank] for t in key)


def summaries(idx, example, pool):
    words, graph = line(example, pool)
    _, _, v, _ = example
    pivot = v.index(1)
    order = [pivot]+[t for t in range(3) if t != pivot]
    past = {(u, j): tuple(tuple(times(w[t])[:j+int(v[t] == 3)]) for t in order)
            for u, w in words.items() for j in range(12)}
    count = sum(len(d) for d in graph.values())
    metadata = (len(words), len(graph), count, sum(len(d)**2 for d in graph.values()),
                sum(m.bit_count() for d in graph.values() for m in d.values()))
    out = defaultdict(Counter)
    for i, partners in graph.items():
        h = [m.bit_count() for m in partners.values()]
        l = lcm(*h)
        wt = {u: l//m for u, m in zip(partners, h)}
        unit = 1/(l*count*len(partners))
        p = words[i][pivot]
        y = {u: tuple((o, d) for _, o, d in
                      reading(p, words[u][pivot], 1 if i < u else -1, abs(u-i)))
             for u in partners}
        for sign in (1, -1):
            ds = [u for u in partners if (u-i)*sign > 0]
            if len(ds) < 2:
                continue
            for mask, mult in histogram([(0, partners[s]) for s in ds]).items():
                active = [u for j, u in enumerate(ds) if mask >> j & 1]
                if len(active) < 2:
                    continue
                for j, t in enumerate(times(p)):
                    score(active, y, wt, past, sign*(-1)**t % 3, j, unit*mult, out)
    for length in LENGTHS:
        for d in LEVELS:
            row = out[length, d]
            assert abs(row['pivot']-row['early']-row['joint']-row['lost']) < 1.e-10
            assert row['early'] <= row['unmatched']+1.e-10
            yield (idx, length, d, *metadata, *(round(row[k]*10**9) for k in COLUMNS[8:]))


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(COLUMNS)
    pool = catalog()
    for idx, example in enumerate(LINES, 1):
        writer.writerows(summaries(idx, example, pool))
