"""Independent arithmetic and graph checks for the signed-window estimates."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm

from check_divisor_lists import forbidden, literal_tables
from check_increments import read
from check_shared import DL, DU, PL, PU, entropy, logs

UNIT = 10**9


def rates():
    alpha = logs(3)[1]
    assert PL*alpha < 1 < PU*logs(3)[0]
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    assert 8 < 16*PL-2 < 16*PU-2 < 9
    assert 6 < 10*PL < 10*PU < 7
    assert 9*logs(3)[0] > 14 and 4*alpha < 7
    assert 1000 > 410+100 and (1-DU)*10**6-410 > 7000*alpha
    assert 100 > 42*F(3, 2)*alpha
    for cap, limit in [(F(1, 10), F("8.278")), (F(1, 3), F("7.170"))]:
        assert -logs(1-cap)[0]*limit/cap < F("12.583")
    old = {(r[0], r[1]): r[-2] for r in read("parity_residence")}
    for height, f, bound, beta, u, cumulative, raw, whole, joint in (
        (520, 410, 31316, 12583, 2247, "5.292", "1.406", "28.33", "253.51"),
        (0, 410, 31316, 27951, 5368, "11.756", "3.360", "67.70", "563.13"),
        (520, 10, 31569, 37015, 7239, "15.569", "4.568", "91.30", "739.77"),
        (0, 10, 31569, 40691, 8033, "17.115", "5.069", "101.31", "813.23"),
    ):
        assert old[height, f] == beta
        beta = F(beta, 1000)
        assert ((1-DL)*10**6-f)*PU < bound
        assert beta*630929/bound > F(joint)
        assert F(3, 2)*alpha*F(cumulative) < beta
        t = F(u, 10**8)
        b = -logs(1-t)[0]
        low, high = [x/F("1.9992") for x in logs(2*(1-t)/t)]
        for a, z in [(F(".0004"), F("1.92")), (F(".04"), 1)]:
            assert entropy(a, 1)/a+1 < low*z
        assert bound*b+high*F(raw) < beta
        assert bound*(b+high*F(whole)/630929) < beta
    print("Verified four sets of conditional, marginal and circular cutoffs.")


def graph():
    tables, pts = literal_tables()
    bad = forbidden()
    edges = defaultdict(list)
    for u, v in combinations(pts, 2):
        if not tables[u] & tables[v]:
            continue
        if any(a*pts[u][0]+b*pts[v][0] in S for (a, b), S in bad.items()):
            continue
        for x, y in ((u, v), (v, u)):
            gaps = [b-a for a, b in zip(pts[x], pts[y])]
            g = gcd(*gaps)
            assert len(set(gaps)) == 1 and g % 3**16 == 0
            edges[x].append((y, gaps[0]//g, 2**56*g//3**16 % 3**17))
    assert sum(map(len, edges.values())) == 1014 and len(edges) == 38
    return edges


def check_windows(edges):
    # Independently enumerate the cylinder labels as integers, without
    # building disagreement masks. Cache all partial collisions.
    scale = lcm(*(len(row) for row in edges.values()))
    values = [([val for _, _, val in row], scale//len(row)) for row in edges.values()]
    cache = {}

    def measure(a, b, c=0, d=0):
        if (a, b, c, d) not in cache:
            x, y, z, w = 3**a, 3**(b-a), 3**c, 3**(d-c)
            both = weighted = 0
            for row, wt in values:
                freq = Counter((v//x % y, v//z % w) for v in row)
                count = sum(n*n for n in freq.values())
                both += count
                weighted += count*wt
            cache[a, b, c, d] = weighted, both
        return cache[a, b, c, d]

    records = iter(read("carry_windows"))
    count = 0
    for length in range(1, 18):
        for mode in range(3):
            candidates = [(a, a+length, 0, 0) for a in range(18-length) if mode or a == 0]
            if mode == 2:
                for size in range(1, length):
                    for a in range(17-length):
                        for c in range(a+size+1, 18-length+size):
                            candidates.append((a, a+size, c, c+length-size))
            a, b, c, d = min(candidates, key=lambda w: (-measure(*w)[0], w))
            total = scale*1014
            prev = total
            s = F(0)
            for j in range(a+1, b+1):
                next_mass = measure(a, j)[0]
                s += 1-F(next_mass, prev)
                prev = next_mass
            for j in range(c+1, d+1):
                next_mass = measure(a, b, c, j)[0]
                s += 1-F(next_mass, prev)
                prev = next_mass
            assert prev == measure(a, b, c, d)[0]
            assert next(records) == (length, mode, 16+a, 16+b, 16+c if d else 0,
                                     16+d if d else 0, measure(a, b, c, d)[1],
                                     round(F(UNIT*prev, total)), round(UNIT*s))
            count += 1
    assert len(cache) == 3213 and next(records, None) is None
    print(f"Checked all {len(cache):,} one- and two-interval masks and {count} summaries.")


def check_steps(edges):
    # Recompute every digit from A*g, and the carry from the truncated
    # whole-word sum. Group by agreement on the indicated slice only.
    saved = {(t[0], t[1]): t for t in read("carry_steps")}
    assert len(saved) == 153
    places = {u: [11+i for i in range(12, -1, -1) if u >> i & 1] for u in edges}
    for j in range(17):
        pow3 = 3**j
        for a in range(j+1):
            count = [0]*5
            wt = [F(0)]*5
            bound = F(0)
            for u, edges_u in edges.items():
                by = defaultdict(list)
                for v, sign, val in edges_u:
                    delta = [sign*((1 << b)-(1 << c)) for c, b in zip(places[u], places[v])]
                    raw = sum(x*3**r for r, x in enumerate(delta[:j]))
                    carry = raw//pow3 % 3
                    digit = val//pow3 % 3
                    if j < 9:
                        omitted = (carry-sign*2**places[u][j]) % 3
                        assert omitted != digit and (digit-carry-delta[j]) % 3 == 0
                    else:
                        assert carry == digit
                        omitted = None
                    by[val % pow3 // 3**a].append((digit, carry, omitted))
                for block in by.values():
                    size = len(block)
                    probs = Counter(v if j >= 9 else f for v, _, f in block)
                    if j >= 9:
                        minimum = F(sum(freq*freq for freq in probs.values()))
                    else:
                        cap = size-max(probs.values())
                        minimum = (cap*cap+F((size-cap)**2, 2) if 3*cap < size
                                   else F(size*size, 3))
                    unit = F(1, len(edges_u)*1014)
                    bound += unit*(size*size-minimum)
                    counts = Counter()
                    for (d, h, _), (e, k, _) in product(block, repeat=2):
                        counts[0] += 1
                        if d == e:
                            if h != k:
                                counts[3] += 1
                        else:
                            counts[2 if h == k else 1 if (d-e-h+k) % 3 == 0 else 4] += 1
                    for i, n in counts.items():
                        count[i] += n
                        wt[i] += n*unit
            failure = wt[1]+wt[2]+wt[4]
            assert failure <= bound
            out = [wt[0], *(x/wt[0] for x in (failure, bound, wt[3], wt[4]))]
            expected = (a+16, j+16, *count, *(round(x*UNIT) for x in out))
            assert expected == saved[a+16, j+16]
    print("Checked 153 histories by signed sums and direct ternary digits.")


def gadgets():
    from carry_gadgets import word
    total = 0
    for row in read("carry_gadgets"):
        m, k, h, r, n, w, groups, best, base, deg, full, passing, hits, prob, inc = row
        assert 3**(k-1) < 2**m < 3**k
        assert 2**h <= F(m**m, k**k*(m-k)**(m-k)) < 2**(h+1)
        v = (3**k+k*3**(k-1)//2**m)//2**h
        assert 3**r <= 2*v+1 < 3**(r+1) and r > w+7*n
        H = 3**r
        inv = pow(2**(m+h), -1, 3**k)
        powers = [3**i for i in range(k+1)]
        rotations = defaultdict(list)
        all_bins, labels = set(), []
        for x in range(1 << n):
            triple = []
            for i in range(3):
                bits = word(m, n, x, i)
                ones = [a for a, b in enumerate(bits) if b]
                assert len(ones) == k and sum(bits[-16:]) == w
                assert all(powers[idx] >= 2**a for idx, a in enumerate(ones))
                link = sum(powers[idx] << a for idx, a in enumerate(reversed(ones)))
                z, nu = divmod(link*inv % 3**k, H)
                triple.append(nu)
                all_bins.add(z)
            labels.append(triple)
            rotations[tuple(sorted(range(3), key=triple.__getitem__))].append(x)
        assert groups == len(rotations) <= 3 and len(all_bins) == full == 3*(1 << n)
        assert len(set(sum(labels, []))) == full
        order = min(rotations, key=lambda p: (-len(rotations[p]), p))
        ix = sorted(rotations[order], key=lambda i: labels[i][order[0]])
        assert ix[0] == base and len(ix) == best == deg+1 and passing == 0
        diffs = []
        for x in ix[1:]:
            gap = [a-b for a, b in zip(labels[x], labels[base])]
            assert len(set(gap)) == 1 and gap[0] > 0
            diffs.append(gap[0]*2**(m+h) % H)
        # Locate the first differing symbol and check the integer carry
        # passed through it against the actual difference of both labels.
        ranks = [sum(word(m, n, 0, 0)[m-16-10*b:]) for b in range(n)]
        for (i, x), (j, y) in combinations(enumerate(ix[1:]), 2):
            bit = ((x ^ y) & -(x ^ y)).bit_length()-1
            rank = ranks[bit]
            sign = 1 if x >> bit & 1 else -1
            t = m-16-10*bit-5
            offset = sign*2**t
            assert (diffs[i]-diffs[j]-18*offset*3**rank) % 3**(rank+3) == 0
            assert (12*offset//3) % 3 and (4*offset+2*offset) % 3 == 0
            assert 2*offset % 3
            total += 2
        last = deg**2
        accum = F(0)
        for q in range(1, r+1):
            freq = Counter(d % 3**q for d in diffs)
            curr = sum(x*x for x in freq.values())
            accum += 1-F(curr, last)
            last = curr
        assert (hits, prob, inc) == (deg*(deg-1), round(F(UNIT*last, deg**2)), round(UNIT*accum))
    assert total == 111394, total
    print(f"Checked {total:,} ordered first differences in eight terminal examples.")



def shifted_readings():
    # Actual entropy depth, no family assumptions. The scalar carry identity
    # applies whenever v*g is the signed gap. Try every divisor, both orders.
    from carry_gadgets import parameters
    count, nonunit, pairs = 0, 0, 0
    for m in range(8, 21):
        k, h, r = parameters(m)
        D, A = 3**k, 2**(m+h)
        inv = pow(A, -1, D)
        by = defaultdict(list)
        for xy in combinations(range(m), k):
            if any(3**i < 2**x for i, x in enumerate(xy)):
                continue
            pos = xy[::-1]
            link = sum(3**j << x for j, x in enumerate(pos))
            z, nu = divmod(link*inv % D, 3**r)
            by[z].append((nu, pos))
        for row in by.values():
            for (n, X), (q, Y) in product(row, repeat=2):
                w = q-n
                if not w:
                    continue
                pairs += 1
                diff = [(1 << y)-(1 << x) for x, y in zip(X, Y)]
                for g in range(1, abs(w)+1):
                    if w % g:
                        continue
                    v = u = w//g
                    b = 0
                    while u % 3 == 0:
                        u //= 3
                        b += 1
                    carry = sum(d*3**j for j, d in enumerate(diff[:b]))//3**b
                    for j in range(k-b):
                        i = j+b
                        partial = sum(d*3**idx for idx, d in enumerate(diff[:i]))
                        assert carry*3**i == partial-v*(A*g % 3**j)
                        digit = A*g//3**j % 3
                        assert digit == (carry+diff[i])*pow(u, -1, 3) % 3
                        assert digit != (carry-(-1)**X[i])*pow(u, -1, 3) % 3
                        carry = (carry+diff[i]-u*digit)//3
                        count += 1
                        nonunit += bool(b)
    assert (count, pairs, nonunit) == (8664, 366, 2320)
    print(f"Verified {count:,} trit readings in {pairs:,} ordered pairs at entropy depth, "
          f"including {nonunit:,} with a nonunit coefficient.")


if __name__ == "__main__":
    rates()
    shifted_readings()
    gadgets()
    graph_data = graph()
    check_windows(graph_data)
    check_steps(graph_data)
