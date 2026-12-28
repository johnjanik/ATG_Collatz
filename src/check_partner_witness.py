"""Verify the fourth-line witness with whole links and ordered face pairs."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product

from check_increments import read
from check_matched_carries import explicit
from check_quotient_faces import admissible, full_bins
from check_separated import odd
from check_stride import CUTS, pieces
from partner_witness import A, B, CASE, REF


def verify():
    words, graph, traces = explicit(CASE)
    labels = full_bins(CASE)
    n = sum(map(len, graph.values()))
    row = graph[0]
    # Inspect every adjacent inclusion, not just those used at base zero.
    tests = 0
    for i, options in graph.items():
        for sign in (-1, 1):
            arm = sorted((u for u in options if sign*(u-i) > 0), key=lambda t: abs(t-i))
            for u, v in zip(arm, arm[1:]):
                assert options[v] <= options[u]
                tests += 1
    assert tests == 1905
    by_face = defaultdict(set)
    for a in row:
        if a < 0:
            for f in row[a]:
                by_face[f].add(a)
    faces = {f for f, group in by_face.items() if len(group) == 15}
    ids = by_face[min(faces)]
    assert all(by_face[f] == ids for f in faces)
    assert set(A+B+(REF,)) <= ids
    _, bb, _, rr, ss = [list(pieces(*p)) if k != 2 else [] for k, p in enumerate(CUTS)]
    for pair, z in (((31, 55), 4), ((55, 79), 8)):
        l = list(map(set, combinations(bb, 2))).index(set(pair))
        f = (l, rr.index(127), ss.index(303))
        assert f in faces and labels[f] == z

    past = {a: tuple(odd(words[a][0])) for a in ids}
    paths = {a: traces[0, a] for a in row}
    refs = [u for u in row if paths[u][:2] == ((0, 0), (2, 2))]
    assert REF in refs and all(paths[r][2] == (0, 1) for r in refs)
    assert len({w for u in CASE[3] for w in words[u]}) == 36
    assert len({u-v for u, v in permutations(A+B, 2)}) == 90
    for t, digit in enumerate((A, B)):
        for a in digit:
            assert past[a][:2] == (17, 15)  # add 11 in the full word
            assert paths[a][:3] == ((0, 0), (0, 0), (t, t))
    freq = Counter(u-v for u, v in permutations(ids, 2))
    valid = {(a, b) for a, b in permutations(A+B, 2)
             if freq[a-b] == 1 and b in graph[a] and faces <= graph[a][b]}
    for i in (1, 3):
        assert set(product((A[0], A[i], B[i]), (B[0], A[i+1], B[i+1]))) <= valid

    # Independently enumerate all orders of the two groups of five labels.
    good = set()
    for left in permutations(A):
        for right in permutations(B):
            x, y = left[0], right[0]
            if (x, y) in good or (x, y) not in valid:
                continue
            if all((u, v) in valid for i in (1, 3)
                   for u in (x, left[i], right[i]) for v in (y, left[i+1], right[i+1])):
                good.add((x, y))
    weights = {a: F(1, len(row[a])) for a in row}
    scores = {a: ranks[2] for a, _, ranks in admissible(ids, past, paths, 1, weights)
              if a in refs}
    assert all(set(A+B) <= scores[r].keys() for r in refs)
    first = sum(weights[a] for a in ids)
    raw = sum(weights[x]*weights[y] for x, y in good)*len(refs)
    score = sum(weights[x]*weights[y]*(marks[x]*marks[y])**2
                for marks in scores.values() for x, y in good)
    tail = defaultdict(list)
    for f in faces:
        tail[f[1:]].append(labels[f])
    switch = sum(F(1, len(faces)*len(zs)) for zs in tail.values()
                 for z, t in product(zs, repeat=2) if z != t)
    factor = len(faces)*switch/(12*n*len(row)*first)
    result = (len(words), len(graph), n, len(row), len(ids), len(faces), len(tail),
              sum(len(set(zs)) >= 2 for zs in tail.values()), len(refs), len(good))
    for number in (switch, raw*factor, score*factor):
        result += number.numerator, number.denominator
    assert [result] == list(read('partner_witness'))
    print('Verified two disjoint sets of alternatives, 1905 inclusions and all exact weights.')


if __name__ == '__main__':
    verify()
