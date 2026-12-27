"""Potentials for chronological odd ranks and counts of carry-only failures."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, lcm, log2, sqrt
import sys

from carry_gadgets import parameters
from carry_windows import paths
from divisor_lists import compatible, histogram, layers, masks

DEPTH = 7
UNIT = 10**10
POTENTIAL = ("length", "ready_bits", "potential_e10")
HISTOGRAM = ("law", "sign_disagreements", "comparisons", "probability_ppb",
             "carry_only_ppb", "sign_only_ppb", "reinforce_ppb", "cancel_ppb",
             "failure_ppb")
TRIPLES = ("m", "k", "h", "trits", "words", "bins", "directed", "comparisons",
           "distinct_gaps", "first_carry", "cancel_then_carry", "sign_disagreements",
           "carry_only", "sign_only", "reinforce", "cancel")


def potentials():
    """Search only. Round up the answers and certify separately by exact arithmetic."""
    p = 1/log2(3)
    s = sqrt(p*(1-p))
    flip = str.maketrans("01", "10")
    states = ["".join(bits) for n in range(1, DEPTH+1)
              for bits in product("01", repeat=n)]
    tail = ["0*", "1*"]

    def index(word):
        return word if len(word) <= DEPTH else word[0]+"*"

    edges = {w: tuple(index(t.translate(flip))
                      for t in (w, w[1:]+"1", w[1:], w+"1")) for w in states}
    v = {w: 0. for w in states+tail}
    v[""] = 1.
    for _ in range(500):
        top = max(v[w] for w in states+tail if len(w) == DEPTH or "*" in w)
        new = {"": 1.}
        for w in states+tail:
            if "*" in w:
                a = d = v[w.translate(flip)]
                b = c = top
            else:
                a, b, c, d = (v[t] for t in edges[w])
            eps = 1 if w[0] == "1" else 2**(-2.75)
            factor = 2**(1/18+.15*(.525 if len(w) == 1 else 1)+.000001)
            new[w] = factor*max((1-p)*a+p*eps*b, s*(eps*c+d))
        v = new
    for w in states+tail:
        yield (-1 if "*" in w else len(w), int(w.rstrip("*"), 2), ceil(UNIT*v[w]))


def classify(x, y):
    """Return the sign distance and the four nontrivial counts."""
    count = [0]*4
    for (c, o, d, _), (b, r, t, _) in zip(x, y):
        if c != b or o != r:
            count[0 if o == r else 1 if c == b else 2 if d != t else 3] += 1
    return sum(count[1:]), *count


def histograms():
    # Law 0 is the requested law. In law 1 condition on a common face
    # after drawing a uniform partner and then a uniform one of its faces.
    # Laws 2 and 3 pool triples and face incidences respectively.
    lines = layers()
    tables = masks(lines)
    rows = paths()
    scale = 10**24
    totals = [Counter() for _ in range(4)]
    counts = [Counter() for _ in totals]
    for u, row in rows.items():
        mates = [(0, tables[u] & tables[v]) for v in sorted(lines)
                 if v != u and tables[u] & tables[v] and compatible(lines[u], lines[v])]
        n = len(row)
        assert len(mates) == n
        freq = [mask.bit_count() for _, mask in mates]
        total = sum(freq)
        joint = [[0]*n for _ in row]
        # Integer inverse frequencies. Floor at 24 decimals per support
        # pattern. The independent checker encloses the final rounding.
        base = lcm(*freq)
        inv = [base//v for v in freq]
        for mask, mult in histogram(mates).items():
            active = [i for i in range(n) if mask >> i & 1]
            den = base*sum(inv[i] for i in active)
            for i in active:
                numer = scale*mult*inv[i]
                for j in active:
                    joint[i][j] += numer*inv[j]//den
        assert all(0 <= scale-sum(line) < n*18900 for line in joint)
        for i, j in product(range(n), repeat=2):
            stats = classify(row[i], row[j])
            masses = (F(1, n), F(joint[i][j], scale), 1, F(freq[i]*freq[j], total))
            for table, raw, mass in zip(totals, counts, masses):
                if mass:
                    table[stats] += mass
                    raw[stats[0]] += 1
    for law, table in enumerate(totals):
        denominator = sum(table.values())
        if law == 1:
            assert 0 <= 1014-denominator < F(1, 10**15)
            denominator = 1014
        for distance in sorted({s[0] for s in table}):
            bins = [(s, f) for s, f in table.items() if s[0] == distance]
            sums = [sum(f*s[i] for s, f in bins) for i in range(1, 5)]
            mass = sum(f for _, f in bins)
            raw = counts[law][distance]
            yield (law, distance, raw, *(round(F(t*10**9, denominator))
                                         for t in (mass, *sums, sum(sums[:3]))))


def census(m):
    """Full entropy depth. Scalar comparisons only, without extra key constraints."""
    k, h, r = parameters(m)
    d, a, size = 3**k, 2**(m+h), 3**r
    inv = pow(a, -1, d)
    bins = defaultdict(list)

    def step(i, n, word, power, link):
        if n == k:
            z, nu = divmod(link*inv % d, size)
            bins[z].append((nu, word))
            return
        if power >= 2**(i+1) and i < m-k+n:
            step(i+1, n, word, power, link)
        step(i+1, n+1, word | (1 << i), power*3, 3*link+(1 << i))

    step(0, 0, 0, 1, 0)

    def odd(w):
        return [i for i in range(m-1, -1, -1) if w >> i & 1]

    def path(n, x, q, y):
        v = 1 if q > n else -1
        carry, trits = 0, []
        for i, j in zip(odd(x), odd(y)):
            delta = v*((1 << j)-(1 << i))
            digit = (carry+delta) % 3
            trits.append((carry % 3, delta % 3, digit, None))
            carry = (carry+delta)//3
        assert sum(t[2]*3**i for i, t in enumerate(trits)) == a*abs(q-n) % d
        return trits

    edges = count = distinct = first = after = 0
    totals = [0]*5
    for row in bins.values():
        if len(row) < 2:
            continue
        for n, x in row:
            seq = [(abs(q-n), path(n, x, q, y)) for q, y in row if n != q]
            edges += len(seq)
            for (g, b), (f, c) in combinations(seq, 2):
                count += 1
                totals = [i+j for i, j in zip(totals, classify(b, c))]
                if g == f:
                    continue
                distinct += 1
                j = next(i for i in range(k) if b[i][2] != c[i][2])
                if b[j][1] == c[j][1]:
                    first += 1
                    after += j > 0 and b[j-1][1] != c[j-1][1]
    return (m, k, h, r, sum(map(len, bins.values())), len(bins),
            edges, count, distinct, first, after, *totals)


if __name__ == "__main__":
    for name, head, rows in zip(sys.argv[1:], (POTENTIAL, HISTOGRAM, TRIPLES),
                                (potentials(), histograms(), map(census, range(8, 28))),
                                strict=True):
        with open(name, "w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(head)
            writer.writerows(rows)
