"""Joint incoming carries in rank-two families with the exact quotient at h=4."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm, log2
import sys

from carry_windows import paths
from divisor_lists import compatible, histogram, layers, masks, SHARED
from odd_queues import classify
from rectangle_pairs import lists, stable
from separated import gaps
from stride import catalog, D, G, INV, MOD

EXAMPLES = (
    # Six shared phases, first triple, direction, four scalar translations.
    (SHARED, (-106952251, -39729400, -14887658), (1, 1, 1),
     (0, -9015138, -18797589, -68991426)),
    ((3337601902, 3337652189, 3337925375, 3338191427, 3338561620, 3339307531),
     (3336962090, 3350022773, 3402905317), (1, 1, 1), (0, 42870060, 3688011, 24072471)),
    ((3212521738, 3212645672, 3213734849, 3214487894, 3214827593, 3215853824),
     (3212376053, 3372456128, 3390737839), (3, 1, 1), (0, 53881848, 14699799, 63664299)),
)
FORKS = ('case', 'layer', 'scalar', 'word1', 'word2', 'word3', 'raw', 'pruned',
         'faces', 'with_first', 'all_faces', 'joint_core_faces', 'fork_rank',
         'first1', 'first2', 'first3', 'carry1', 'carry2', 'carry3', 'target',
         'digit', 'outcome', 'cancellations', 'carry_only', 'mixed')
WINDOWS = (1, 2, 4, 9)
WEIGHTS = ('rank', 'selected_fork_ppb', 'switch_ppb', 'intact_0_ppb',
           'intact_01_ppb', 'intact_all_ppb', 'unaligned_ppb', 'branch_ppb') + tuple(
               f'block_{length}_{kind}_ppb' for length in WINDOWS for kind in ('exact', 'near')) + tuple(
               f'prior_{length}_{kind}_ppb' for length in WINDOWS for kind in ('mass', 'error')) + tuple(
               f'joint_{length}_nanobits' for length in WINDOWS)


def times(w):
    return [11+i for i in range(19, -1, -1) if w >> i & 1]


def reading(p, y, v, g):
    # Middle terms begin at rank 13. For v divisible by three, consume the
    # extra term before reading digit 13. The signed numerator is integral.
    delay = int(abs(v) == 3)
    u = v//3**delay
    terms = [(1 << a)-(1 << b) for a, b in zip(times(y), times(p))]
    terms.extend([0]*(8+delay))
    acc = sum(terms[i]*3**i for i in range(delay))
    assert acc % 3**delay == 0
    acc //= 3**delay
    value = (1 << 56)*g
    result = []
    for j in range(20-delay):
        t = terms[j+delay]
        d = value % 3
        assert (acc+t-u*d) % 3 == 0
        result.append((acc*u % 3, t*u % 3, d))  # u is 1 or -1
        acc = (acc+t-u*d)//3
        value //= 3
    return result


def tables(shared, rows):
    xs, ys, _, rs, cs = lists()
    raw = [dict() for _ in rows]
    core = [dict() for _ in rows]
    common = {}
    for a, b in product(xs, ys):
        start = a*3**30+(b << 4)*3**25
        residues = [((start+(r*3**6 << 31)+(c << 42))*INV) % D for r, c in product(rs, cs)]
        key = a, b
        together = (1 << 900)-1
        for i, row in enumerate(rows):
            low, high = min(shared+row)*3**13, max(shared+row)*3**13
            assert high-low < G
            mask = sum(1 << j for j, v in enumerate(residues)
                       if ((v+low) % G)+(high-low) < G)
            raw[i][key] = mask
            core[i][key] = stable(mask, 6, 6)
            together &= mask
        common[key] = stable(together, 6, 6)

    def faces_of(cells):
        pairs = [cells[xs[0], b] & cells[xs[1], b] for b in ys]
        return sum((u & v) << (900*j) for j, (u, v) in enumerate(combinations(pairs, 2)))

    faces = [faces_of(t) for t in core]
    both = faces[0] & faces[1] & faces[2] & faces[3]
    stronger = faces_of(common)
    assert stronger & both == stronger
    return [(sum(v.bit_count() for v in a.values()), sum(v.bit_count() for v in b.values()),
             m.bit_count(), (m & faces[0]).bit_count(), both.bit_count(), stronger.bit_count())
            for a, b, m in zip(raw, core, faces)]


def forks():
    pool = catalog()
    for idx, (six, p, v, shifts) in enumerate(EXAMPLES, 1):
        rows = [tuple(a+t*w for a, w in zip(p, v)) for t in shifts]
        assert all(tuple(sorted(t)) == t for t in rows)
        words = [tuple(pool[x % MOD] for x in row) for row in rows]
        counts = tables(six, rows)
        pivot = v.index(1)
        prev = [13+next(i for i, (s, t) in enumerate(zip(times(x), times(y))) if s != t)
                for x, y in zip(words[2], words[3])]
        rank = prev[pivot]
        j = rank-13
        info = [[reading(a, b, w*(1 if shift > 0 else -1), abs(shift))
                 for a, b, w in zip(words[0], row, v)] for shift, row in zip(shifts, words)]
        ref = info[1][pivot]
        target = (ref[j][1]+ref[j][2]+(-1)**times(words[0][pivot])[j]
                  *(1 if shifts[2] > 0 else -1)) % 3
        for i, (shift, row) in enumerate(zip(shifts, words)):
            path = info[i][pivot]
            cat = [('Q' if d == e else 'B') if o == f else ('L' if d == e else 'N')
                   for (_, o, d), (_, f, e) in zip(path, ref)]
            if i >= 2:
                assert 'B' in cat and 'L' in cat and 'N' not in cat
            yield (idx, i, shift, *row, *counts[i], rank, *prev,
                   *(a[j][0] for a in info[i]), target, path[j][2],
                   'QBLN'.index(cat[j]) if i else -1,
                   *(cat.count(s) if i else -1 for s in 'LBN'))


def bucket(z, j, a):
    # Information before the delayed test at j. The half at i is the
    # only one of the earlier gaps not fully exposed.
    i = j-a-1
    return (z[:i], z[i] % (2*3**a), z[i+1:j])


def weight_rows():
    lines = layers()
    available = masks(lines)
    stats = [Counter() for _ in range(9)]
    for u, table in paths().items():
        vs = [v for v in sorted(lines) if v != u and available[u] & available[v]
              and compatible(lines[u], lines[v])]
        masks_u = [available[u] & available[v] for v in vs]
        size = [m.bit_count() for m in masks_u]
        cost = lcm(*size)
        wt = [cost//s for s in size]
        unit = F(1, 1014*len(vs)*cost)
        z = [gaps(v) for v in vs]
        # Reveal just signs and digits of the reference before each block.
        ref_groups = defaultdict(list)
        history = [tuple((o, d) for _, o, d, _ in h[:9]) for h in table]
        for i, h in enumerate(history):
            for cut in range(9):
                ref_groups[h[:cut]].append(i)
        # The same key-only prediction for both draws, omitting their faces.
        diffuse = {}
        for j in range(9):
            for length in WINDOWS:
                cut = max(0, j-length+1)
                for h in history:
                    prefix = h[:cut]
                    labels = Counter(sum(history[x][j]) % 3 for x in ref_groups[prefix])
                    diffuse[j, length, prefix] = 10*max(labels.values()) < 9*sum(labels.values())
        selections = []
        for ref in table:
            good = set()
            for i, path in enumerate(table):
                _, b, a, t, l = classify(path, ref)
                if b and l and not a+t:
                    good.add(i)
            selections.append(good)
        # For each face use the unselected posterior before conditioning
        # on separation. All three varying parts of this graph are copies.
        cells = histogram([(0, x) for x in masks_u])
        for sign in (1, -1):
            oriented = sum(1 << i for i, v in enumerate(vs)
                           if sign*(lines[v][0]-lines[u][0]) > 0)
            groups = Counter()
            for mask, count in cells.items():
                groups[mask & oriented] += count
            for mask, mult in groups.items():
                active = [i for i in range(len(vs)) if mask >> i & 1]
                if len(active) < 2:
                    continue
                for j, out in enumerate(stats):
                    nodes = defaultdict(list)
                    for i in active:
                        nodes[z[i][:j]].append(i)
                    # t-weight removes singleton cells exactly. For positive
                    # t the target has to match every contributing prefix.
                    forks_at_j = []
                    labels = defaultdict(set)
                    for prefix, ids in nodes.items():
                        if len({z[i][j] % 2 for i in ids}) < 2:
                            continue
                        forbidden = table[ids[0]][j][3]
                        assert {table[i][j][3] for i in ids} == {forbidden}
                        keys = [bucket(prefix, j, a) for a in range(j)]
                        for a, key in enumerate(keys):
                            labels[a, key].add(forbidden)
                        forks_at_j.append((ids, keys, forbidden))
                    pref_mass = defaultdict(Counter)
                    for ids, keys, forbidden in forks_at_j:
                        minority = min(sum(wt[i] for i in ids if z[i][j] % 2 == b) for b in (0, 1))
                        for length in WINDOWS:
                            cut = max(0, j-length+1)
                            pref_mass[length, z[ids[0]][:cut]][forbidden] += minority
                    for ids, keys, forbidden in forks_at_j:
                        s = sign*(-1)**(25-sum(1+x for x in gaps(u)[:j+1]))
                        low = min(sum(wt[i] for i in ids if z[i][j] % 2 == b) for b in (0, 1))
                        # On the repeated-coordinate graph the two posteriors
                        # agree. Only the entropy term of equation (30) remains.
                        size_at_node = sum(wt[i] for i in ids)
                        x = low / size_at_node
                        bits = -x*log2(x)-(1-x)*log2(1-x)
                        for r, ref in enumerate(table):
                            _, o, d, _ = ref[j]
                            target = (s+o+d) % 3
                            out['prior'] += unit*mult*low
                            if o not in (0, s % 3) or target != forbidden:
                                out['off'] += unit*mult*low
                                continue
                            passing = []
                            for length in WINDOWS:
                                cut = max(0, j-length+1)
                                first = pref_mass[length, z[ids[0]][:cut]]
                                refs = ref_groups[history[r][:cut]]
                                hits = sum(first[(s+y+d) % 3] for t in refs
                                           for y, d in [history[t][j]] if y in (0, s % 3))
                                total = sum(first.values())*len(refs)
                                if 10*hits >= 9*total:
                                    passing.append((length, hits == total))
                                    if diffuse[j, length, history[ids[0]][:cut]]:
                                        assert not diffuse[j, length, history[r][:cut]]
                                        mass = unit*mult*size_at_node
                                        out[length, 'mass'] += mass
                                        out[length, 'error'] += unit*mult*low
                                        out[length, 'bits'] += float(mass)*bits
                            sel = [i for i in ids if i in selections[r]]
                            a, b = (sum(wt[i] for i in sel if z[i][j] % 2 == t) for t in (0, 1))
                            if a*b == 0:
                                continue
                            assert j and target == forbidden and o in (0, s % 3)
                            out['mass'] += unit*mult*(a+b)
                            weight = unit*mult*F(2*a*b, a+b)
                            out['switch'] += weight
                            intact = [labels[k, key] == {target} for k, key in enumerate(keys)]
                            for length, exact in passing:
                                if exact:
                                    out[length, 'exact'] += weight
                                out[length, 'near'] += weight
                            for label, stop in (('zero', 1), ('one', 2), ('all', j)):
                                if all(intact[:stop]):
                                    out[label] += weight
    for j, row in enumerate(stats):
        cols = ('mass', 'switch', 'zero', 'one', 'all', 'off', 'prior')
        cols += tuple(product(WINDOWS, ('exact', 'near')))
        cols += tuple(product(WINDOWS, ('mass', 'error')))
        cols += tuple((length, 'bits') for length in WINDOWS)
        yield (j+16, *(round(row[x]*10**9) for x in cols))


if __name__ == '__main__':
    opts = {'forks': (FORKS, forks), 'weights': (WEIGHTS, weight_rows)}
    if len(sys.argv) != 2 or sys.argv[1] not in opts:
        raise SystemExit('usage: triple_carries.py forks|weights')
    writer = csv.writer(sys.stdout, lineterminator='\n')
    header, rows = opts[sys.argv[1]]
    writer.writerow(header)
    writer.writerows(rows())
