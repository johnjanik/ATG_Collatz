"""Verify the trit comparisons by cancellation within each disclosed class."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product

from check_increments import read


def verify_deficits(row, paths, past, bins, index):
    # Whole-word lists, link order and cell paths from check_quotient_compatibility.
    tables = defaultdict(lambda: defaultdict(list))
    for u, faces in row.items():
        for f in faces:
            tables[u < 0, f[1:], index[f]][bins[f]].append(u)
    groups = [Counter() for _ in range(4)]
    for table in tables.values():
        for mask in range(4):
            merged = defaultdict(list)
            for z, ids in table.items():
                code = (z//3 if mask & 2 else -1, z % 3 if mask & 1 else -1)
                merged[code].append(tuple(sorted(ids)))
            for pools in merged.values():
                groups[mask][tuple(sorted(pools))] += 1

    @cache
    def splits(ids, j, k):
        # Sum ordered draws through the exact face, before any disclosure.
        reach = defaultdict(F)
        for u in ids:
            reach[past[u][:j]] += F(1, len(row[u]))
        out = defaultdict(Counter)
        for u, v in product(ids, repeat=2):
            o, c = paths[u][j]
            s, d = paths[v][j]
            if o or not s or past[u][:j] != past[v][:j]:
                continue
            assert (c+s) % 3 == d
            out[past[u][:k], s][c] += 1/(reach[past[u][:j]]*len(row[u])*len(row[v]))
        return out

    @cache
    def refs(j, k, s, c):
        pairs = {(0, (c+s) % 3), (s, c)}
        y = defaultdict(list)
        for path in paths.values():
            y[path[:k]].append(int(path[j] in pairs))
        return Counter((len(x), sum(x)) for x in y.values())

    unit = 10**18
    weight = F(unit*10**12, 12*len(row)**2)
    prices = (1, 2, 4, 8, 16)
    sums, upper = Counter(), Counter()
    for length, mask in product((1, 2, 4), range(4)):
        for pools, mult in groups[mask].items():
            for j in range(12):
                k = max(0, j+1-length)
                block = defaultdict(list)
                for pool in pools:
                    for key, data in splits(pool, j, k).items():
                        block[key].append((data, sum(data.values())))
                for (_, s), counts in block.items():
                    for c in set().union(*(d for d, _ in counts)):
                        for (den, hit), count in refs(j, k, s, c).items():
                            entries = [(den*d[c], den*total-hit*d[c]) for d, total in counts]
                            for price in prices:
                                pos, neg = 0, 0
                                for active, penalty in entries:
                                    score = active-price*penalty
                                    pos += max(0, score)
                                    neg += max(0, -score)
                                if not pos:
                                    break
                                cancelled = min(pos, neg)
                                for i, mass in enumerate((pos, pos-cancelled, cancelled)):
                                    if mass:
                                        key = length, mask, price, i
                                        amount = mass*mult*count*weight
                                        sums[key] += int(amount)
                                        upper[key] += -(-amount.numerator//amount.denominator)
    expected = []
    for key in product((1, 2, 4), range(4), prices):
        vals = []
        for i in range(3):
            slot = (*key, i)
            z = round(F(sums[slot], unit))
            assert z == round(F(upper[slot], unit))
            if i == 2 and z == 0:
                assert upper[slot] == 0  # exact absence of conflicting signs
            vals.append(z)
        expected.append((*key, *vals))
    assert expected == list(read('quotient_deficit'))
    print('Verified all 60 deficit rows by positive and negative sums at whole-word bins.')


if __name__ == '__main__':
    from check_quotient_compatibility import verify
    verify()
