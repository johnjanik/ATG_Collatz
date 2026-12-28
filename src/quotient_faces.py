"""Two independent continuations at a fixed base in the three reduced graphs."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
import sys

from matched_carries import LINES, catalog, line, reading, times
from rectangle_pairs import lists
from stride import D, G, INV
from tree_differences import trie

HEADER = ('line', 'withheld', 'distinct', 'marked', 'unique', 'repeated',
          'same_tail', 'same_head', 'both_separately', 'max_bins',
          'opposite', 'resampled', 'different_bin')
LENGTHS = (1, 2, 4)


def bins(six):
    """Choose the first corner on each face. Middle phases include 3^13."""
    aa, bb, _, rr, ss = lists()
    result = []
    for (b, _), r, s in product(combinations(bb, 2), rr, ss):
        other = aa[0]*3**30 + (b << 4)*3**25 + (r << 31)*3**6 + (s << 42)
        result.append((other*INV + six[0]*3**13) % D // G)
    return result


def by_face(row, sign, i):
    parts = {(): (1 << 18900)-1}
    for a, mask in sorted(row.items()):
        if sign*(a-i) < 0:
            continue
        pieces = {}
        for ids, current in parts.items():
            if current & mask:
                pieces[ids+(a,)] = current & mask
            if current & ~mask:
                pieces[ids] = current & ~mask
        parts = pieces
    for ids, mask in parts.items():
        if len(ids) < 2:
            continue
        cells = []
        while mask:
            bit = mask & -mask
            cells.append(bit.bit_length()-1)
            mask ^= bit
        yield ids, cells


def seen(paths, carry, length, wt):
    """The exact two gates. References may be anywhere in the key's row."""
    active = defaultdict(lambda: defaultdict(dict))
    for p, (c, choices, target) in carry.items():
        j = len(p)
        k = max(0, j+1-length)
        if any(len(q) == j and p[:k] == q[:k] and v[0] != c for q, v in carry.items()):
            continue
        miss = {path[:k] for path in paths.values() if path[j] not in target}
        mass = Counter()
        for u in choices:
            mass[paths[u][j][0]] += wt[u]
        for ref, path in paths.items():
            if path[:k] not in miss:
                for u in choices:
                    o = paths[u][j][0]
                    active[ref][j][u] = (bool(o), F(min(mass.values()), mass[o]))
    return active


def resample(groups, label, relevant, weights):
    """Draw twice given layers, tail, base size and uniqueness, with the same rank."""
    # All faces in a class enter the denominator, including unmarked ones.
    by_tail = defaultdict(list)
    for index in relevant:
        for f in groups[index][1]:
            by_tail[f % 900].append((index, label[f]))
    result = [F(0)]*3
    for cells, count in Counter(map(tuple, by_tail.values())).items():
        total = F(0)
        marked = Counter()
        for index, z in cells:
            price = groups[index][0]/2
            total += price
            marked[z] += price*weights.get(index, 0)
        mass = sum(marked.values())
        if mass:
            result[0] += count*mass
            result[1] += count*mass**2/total
            result[2] += count*(mass**2-sum(x*x for x in marked.values()))/total
    return result


def measure(idx, example, pool):
    words, graph = line(example, pool)
    label = bins(example[0])
    pi = example[2].index(1)
    past = {u: times(y[pi]) for u, y in words.items()}
    n = sum(map(len, graph.values()))
    totals = {l: [F(0)]*7 for l in LENGTHS}
    maxima = Counter()
    scores = {l: [F(0)]*3 for l in LENGTHS}
    for i, row in graph.items():
        # Scale inverse placement masses to integer weights.
        den = lcm(*(m.bit_count() for m in row.values()))
        wt = {a: den//m.bit_count() for a, m in row.items()}
        paths = {u: tuple((o, d) for _, o, d in
                      reading(words[i][pi], words[u][pi], 1 if u > i else -1, abs(u-i)))[:12]
                 for u in row}
        for sign in (1, -1):
            occurrences = defaultdict(list)
            groups = []
            relevant = defaultdict(list)
            ranks = defaultdict(dict)
            for ids, faces in by_face(row, sign, i):
                index = len(groups)
                mass = sum(wt[u] for u in ids)
                unit = F(2, n*den*mass*len(row))
                groups.append((unit, faces))
                freq = Counter(b-a for a, b in combinations(ids, 2))
                for a, b in combinations(ids, 2):
                    if freq[b-a] == 1:
                        relevant[a, b, len(ids)].append(index)
                distinct = len(faces)*unit*len(row)*sum(wt[a]*wt[b] for a, b in combinations(ids, 2))
                choices = {}
                trie({u: past[u] for u in ids}, wt, choices)
                details = {}
                for p, (_, options) in choices.items():
                    j = len(p)
                    s = sign*(-1)**past[i][j] % 3
                    c, = {(paths[u][j][1]-paths[u][j][0]) % 3 for u in options}
                    details[p] = c, options, {(0, (c+s) % 3), (s, c)}
                for length in LENGTHS:
                    totals[length][0] += distinct
                    for ref, nodes in seen(paths, details, length, wt).items():
                        live = set().union(*nodes.values())
                        for j, opts in nodes.items():
                            for a, b in combinations(sorted(opts), 2):
                                if opts[a][0] != opts[b][0] and freq[b-a] == 1:
                                    ranks[length, ref, j, a, b, len(ids)][index] = opts[a][1]*opts[b][1]
                        for a, b in combinations(sorted(live), 2):
                            totals[length][1] += unit*len(faces)*wt[a]*wt[b]
                            if freq[b-a] == 1:
                                occurrences[length, ref, a, b].append(index)
            score_cache = {}
            for (length, ref, j, a, b, size), weights in ranks.items():
                source = tuple(relevant[a, b, size])
                key = source, tuple(weights.items())
                if key not in score_cache:
                    score_cache[key] = resample(groups, label, source, weights)
                for k, mass in enumerate(score_cache[key]):
                    scores[length][k] += mass*wt[a]*wt[b]/12
            # For one fixed tuple, let all compatible bases in this line compete.
            cache = {}
            for (length, ref, a, b), indices in occurrences.items():
                key = tuple(indices)
                if key not in cache:
                    all_bins = set()
                    tail, head = defaultdict(set), defaultdict(set)
                    for j in key:
                        for f in groups[j][1]:
                            all_bins.add(label[f])
                            tail[f % 900].add(label[f])
                            head[f//900].add(label[f])
                    values = [F(0)]*5
                    for j in key:
                        unit, faces = groups[j]
                        counts = Counter((len(tail[f % 900]) > 1, len(head[f//900]) > 1) for f in faces)
                        for (t, h), cnt in counts.items():
                            for r, hit in enumerate((True, len(all_bins) > 1, t, h, t and h)):
                                if hit:
                                    values[r] += unit*cnt
                    cache[key] = values, len(all_bins)
                values, size = cache[key]
                maxima[length] = max(maxima[length], size)
                for j, value in enumerate(values, 2):
                    totals[length][j] += value*wt[a]*wt[b]
    for length in LENGTHS:
        yield (idx, length, *(round(x*10**9) for x in totals[length]), maxima[length],
               *(round(x*10**12) for x in scores[length]))


if __name__ == '__main__':
    pool = catalog()
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HEADER)
    for idx, case in enumerate(LINES, 1):
        writer.writerows(measure(idx, case, pool))
