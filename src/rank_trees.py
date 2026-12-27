"""Backward rank coding and balanced subtree counts on the three terminal lines."""

from collections import Counter, defaultdict
import csv
from math import lcm
import sys

from divisor_lists import histogram
from matched_carries import LENGTHS, LEVELS, LINES, catalog, line, reading, times

COLUMNS = ('line', 'length', 'tenths', 'product', 'hit', 'mean_size',
           'tail_two', 'capacity_two', 'supports_two', 'packed_depth', 'packed_two', 'max_depth')


def combine(children, j, marked):
    """Children have masses indexed by tail sets. Sum like signs first.

    Return the rank code, capacities and a simultaneous fractional packing.
    The empty schedule is always present. Zero masses are omitted.
    """
    code, cap = (Counter(), Counter()), (Counter(), Counter())
    fair = Counter(), Counter()
    for bit, (a, b, c) in children:
        code[bit].update(a)
        cap[bit].update(b)
        fair[bit].update(c)
    result, possible = code[0]+code[1], cap[0]+cap[1]
    packed = fair[0]+fair[1]
    if marked:
        for s, w in (code[0] & code[1]).items():
            result[s] -= w
            result[s | (1 << j)] = w
        for s, w in (cap[0] & cap[1]).items():
            possible[s | (1 << j)] = 2*w
        for s, w in (fair[0] & fair[1]).items():
            packed[s] -= 2*w
            packed[s | (1 << j)] = 2*w
    return result, possible, +packed


def fold(tree, marked):
    if isinstance(tree, int):
        return tuple(Counter({0: tree}) for _ in range(3))
    prefix, children = tree
    parts = [(a % 2, fold(t, marked)) for a, t in children.items()]
    return combine(parts, len(prefix), prefix in marked)


def trie(paths, weights, choices, prefix=()):
    """Compress forced times. Label every possible split by its full pivot past."""
    if not paths or not next(iter(paths.values())):
        return sum(weights[u] for u in paths)
    groups = defaultdict(dict)
    bit = Counter()
    for u, (a, *tail) in paths.items():
        groups[a][u] = tail
        bit[a % 2] += weights[u]
    kids = {a: trie(g, weights, choices, prefix+(a,)) for a, g in groups.items()}
    if len(kids) == 1:
        return next(iter(kids.values()))
    if len(bit) == 2:
        choices[prefix] = (min(bit.values()), tuple(paths))
    return prefix, kids


def score(active, y, wt, pivot, sign, anchor, unit, out):
    choices = {}
    tree = trie({u: pivot[u] for u in active}, wt, choices)
    if not choices:
        return
    details = {}
    for p, (w, ids) in choices.items():
        j = len(p)
        s = sign*(-1)**anchor[j] % 3
        c, = {(y[u][j][1]-y[u][j][0]) % 3 for u in ids}
        hits = {u for u in y if y[u][j] in ((0, (c+s) % 3), (s, c))}
        details[p] = (s, c, w, hits)
    cache = {}
    for length in LENGTHS:
        def cut(p):
            return max(0, len(p)+1-length)

        past = defaultdict(Counter)
        for p, (_, c, w, _) in details.items():
            past[len(p), p[:cut(p)]][c] += w
        tests = defaultdict(lambda: defaultdict(set))
        for p, (_, c, w, hits) in details.items():
            if not hits:
                continue
            k = cut(p)
            hist = past[len(p), p[:k]]
            groups = defaultdict(list)
            for u, path in y.items():
                groups[path[:k]].append(u)
            for ids in groups.values():
                good = hits.intersection(ids)
                for level in LEVELS:
                    if (hist[c]*10 >= (10-level)*sum(hist.values())
                            and 10*len(good) >= (10-level)*len(ids)):
                        out[length, level]['product'] += unit*w*len(ids)
                        for u in good:
                            tests[level][u].add(p)
        for level, by_reference in tests.items():
            row = out[length, level]
            for marks, n in Counter(map(frozenset, by_reference.values())).items():
                if marks not in cache:
                    code, cap, fair = fold(tree, marks)
                    pairs = [w for i, w in cap.items() if i.bit_count() == 2]
                    hit = sum(choices[p][0] for p in marks)
                    assert 2*hit == sum(w for i, w in cap.items() if i.bit_count() == 1)
                    cache[marks] = (hit, sum(i.bit_count()*w for i, w in code.items()),
                                    sum(w for i, w in code.items() if i.bit_count() >= 2),
                                    sum(pairs), cap[0]*bool(pairs),
                                    sum(w*i.bit_count() for i, w in fair.items()),
                                    sum(w for i, w in fair.items() if i.bit_count() >= 2),
                                    max(map(int.bit_count, cap)))
                for key, value in zip(COLUMNS[4:], cache[marks]):
                    if key == 'max_depth':
                        row[key] = max(row[key], value)
                    else:
                        row[key] += n*unit*value


def summaries(idx, example, pool):
    words, graph = line(example, pool)
    pi = example[2].index(1)
    pivot = {u: times(row[pi]) for u, row in words.items()}
    count = sum(map(len, graph.values()))
    out = defaultdict(Counter)
    for i, row in graph.items():
        l = lcm(*(bits.bit_count() for bits in row.values()))
        wt = {u: l//bits.bit_count() for u, bits in row.items()}
        y = {u: tuple((o, d) for _, o, d in
                      reading(words[i][pi], words[u][pi], 1 if i < u else -1, abs(u-i)))
             for u in row}
        for sign in (1, -1):
            ids = [u for u in row if (u-i)*sign > 0]
            if len(ids) < 2:
                continue
            for mask, mult in histogram([(0, row[u]) for u in ids]).items():
                active = [u for j, u in enumerate(ids) if mask >> j & 1]
                if len(active) > 1:
                    score(active, y, wt, pivot, sign, pivot[i], mult/(l*count*len(row)), out)
    for length in LENGTHS:
        for d in LEVELS:
            row = out[length, d]
            yield (idx, length, d, *(round(row[k]*10**9) for k in COLUMNS[3:-1]), row['max_depth'])


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(COLUMNS)
    pool = catalog()
    for idx, example in enumerate(LINES, 1):
        writer.writerows(summaries(idx, example, pool))
