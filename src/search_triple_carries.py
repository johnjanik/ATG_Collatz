"""Optional discovery search for the two non-synchronous four-layer examples."""

from itertools import combinations, product

from carry_windows import paths
from divisor_lists import layers, masks, compatible
from odd_queues import classify
from stride import catalog, MOD, WIDTH
from triple_carries import EXAMPLES, tables, times


def candidates():
    lines = layers()
    available = masks(lines)
    for u, table in paths().items():
        vs = [v for v in sorted(lines) if v != u and available[u] & available[v]
              and compatible(lines[u], lines[v])]
        for r, ref in zip(vs, table):
            partners = []
            for v, path in zip(vs, table):
                _, b, a, t, l = classify(path, ref)
                if b and l and not a+t:
                    partners.append(v)
            for x, y in combinations(partners, 2):
                if not available[u] & available[r] & available[x] & available[y]:
                    continue
                shifts = tuple(lines[w][0]-lines[u][0] for w in (u, r, x, y))
                if shifts[2]*shifts[3] > 0 and odd_change(x, y):
                    yield u, shifts


def odd_change(x, y):
    return next((a-b) % 2 for a, b in zip(times(x), times(y)) if a != b)


def shared(private, v, pool):
    # Reject extra signed equal-cardinality collisions, then greedily
    # adjoin six common symbols in order along the chosen phase interval.
    sums = set()
    for i, j in combinations(range(4), 2):
        for coeff in product((-1, 0, 1), repeat=6):
            value = sum(a*b for a, b in zip(coeff, private[i]+private[j]))
            sums.add((sum(coeff), value))
            if not sum(coeff) and not value:
                if any(a+b for a, b in zip(coeff[:3], coeff[3:])):
                    return None
                if sum(a*b for a, b in zip(coeff[3:], v)):
                    return None
    used = {x for row in private for x in row}
    picked = []
    for x in sorted(t for t in pool if min(used) <= t <= max(used)):
        if x in used or (1, x) in sums:
            continue
        picked.append(x)
        if len(picked) == 6:
            return tuple(picked)
        sums |= {(k+j, a+j*x) for k, a in sums for j in (-1, 1)}
    return None


def search():
    pool = catalog()
    phases = {x: i for i, x in pool.items()}
    options = {False: [], True: []}
    for u, shifts in candidates():
        p = phases[u+(14 << 13)]
        if p+min(shifts) < 0 or p+max(shifts) >= MOD:
            continue
        can = []
        for v in (1, -1, 2, -2, 3, -3, 4, -4):
            if abs(v)*(max(shifts)-min(shifts)) >= WIDTH:
                continue
            _, a, b, c = (v*t for t in shifts)
            for z in pool:
                if z < p and abs(v) != 3:
                    continue
                if z+a in pool and z+b in pool and z+c in pool:
                    can.append((z, v, odd_change(pool[z+b], pool[z+c])))
        for left, right in combinations(sorted(can), 2):
            early = 2-left[2]-right[2]
            nonunit = abs(left[1]) == 3 or abs(right[1]) == 3
            if early < 2-int(nonunit):
                continue
            triples = sorted([(p, 1), left[:2], right[:2]])
            start, v = zip(*triples)
            if next(s for s in triples if abs(s[1]) != 3) != (p, 1):
                continue
            rows = [tuple(a+t*b for a, b in triples) for t in shifts]
            entries = {x for row in rows for x in row}
            span = max(entries)-min(entries)
            if len(entries) == 12 and span < WIDTH and all(r == tuple(sorted(r)) for r in rows):
                options[nonunit].append(((-len(set(map(abs, v))), -early, span),
                                         start, v, shifts, rows))
    for flag in options:
        for _, start, v, shifts, rows in sorted(options[flag]):
            six = shared(rows, v, pool)
            if six and tables(six, rows)[0][-1]:
                yield six, start, v, shifts
                break


if __name__ == '__main__':
    found = tuple(search())
    for data in found:
        print(data)
    assert found == EXAMPLES[1:]
