"""Three parallel four-term progressions on genuine length-52 Collatz words."""

import csv
import sys
from collections import Counter, defaultdict
from itertools import combinations, product

from rectangle_pairs import lists, stable
from terminal_cores import constant, minimum

D = 3**33
A = 2**56
G = 3**31
INV = pow(A, -1, D)
MOD = 3**20
WIDTH = G // 3**13
HEADER = (
    "step", "starts", "separated", "balanced", "start", "second", "third",
    "shared_0", "shared_1", "shared_2", "shared_3", "shared_4", "shared_5",
    "cells", "stable", "bins", "faces", "roots", "all_hit", "all_tie", "all_miss",
    "single_hit", "single_tie", "single_miss", "distance_sum",
)


def catalog():
    # Phases omit the common early and terminal pieces. Divide by 3^13.
    f = pow(2**45, -1, MOD)
    out = {}
    for ones in combinations(range(20), 12):
        w = sum(1 << i for i in ones)
        if minimum(w, 20) == 20:
            out[constant(w)*f % MOD] = w
    assert len(out) == 11433
    return out


def starts(words):
    # Keep all steps for which the four points lie in a short forward arc.
    data = sorted(words)
    cycle = data + [x+MOD for x in data]
    seq = defaultdict(list)
    for i, x in enumerate(data):
        j = i+1
        while 3*(cycle[j]-x) < WIDTH:
            step = cycle[j]-x
            if (x+2*step) % MOD in words and (x+3*step) % MOD in words:
                seq[step].append(x)
            j += 1
    return seq


# A zero-sum relation on a pair of private triples becomes
# b*y + c*z + d*(t'-t)*step = 0 after subtracting the first start.
FORMS = {
    (u[1]+u[4], u[2]+u[5], sum(u[3:])*j)
    for u in product((-1, 0, 1), repeat=6) if sum(u) == 0
    for j in (1, 2, 3)
} - {(0, 0, 0)}


def patterns(step, row):
    for x in row:
        later = sorted((a-x) % MOD for a in row if 0 < (a-x) % MOD < WIDTH-3*step)
        for y, z in combinations(later, 2):
            if y > 3*step and z-y > 3*step:
                yield x, y, z, not any(b*y+c*z+d*step == 0 for b, c, d in FORMS)


def shared(words, x, y, z, step):
    # Greedily add six symbols, forbidding new zero-sum height-one relations.
    free = sorted((p-x) % MOD for p in words if (p-x) % MOD <= z+3*step)
    used = {v+j*step for v in (0, y, z) for j in range(4)}
    sums = {(
        sum(u), (u[1]+u[4])*y+(u[2]+u[5])*z+(i*sum(u[:3])+j*sum(u[3:]))*step
    ) for u in product((-1, 0, 1), repeat=6) for i, j in combinations(range(4), 2)}
    out = []
    for v in free:
        if v in used or (1, v) in sums:
            continue
        out.append(v)
        if len(out) == 6:
            return tuple(out)
        sums |= {(a+d, b+d*v) for a, b in sums for d in (-1, 1)}
    raise ValueError("no six in the selected arc")


def support(x, step, y, z, six):
    xs, ys, _, rs, cs = lists()
    tail = [(3**6*r << 31)+(c << 42) for r, c in product(rs, cs)]
    bins, masks, raw, kept = set(), {}, 0, 0
    for a, b in product(xs, ys):
        early = (a*3**30+(b << 4)*3**25)*INV
        base = [(x*3**13+t*INV+early) % D for t in tail]
        joint = (1 << 900)-1
        clean = joint
        for t in range(4):
            # The nine phases lie on a single arc shorter than G.
            values = six + (t*step, y+t*step, z+t*step)
            left, right = min(values)*3**13, max(values)*3**13
            mask = sum(1 << i for i, v in enumerate(base)
                       if (v+left)//G == (v+right)//G)
            joint &= mask
            clean &= stable(mask, 6, 6)
        raw += joint.bit_count()
        kept += clean.bit_count()
        bins.update(v//G for i, v in enumerate(base) if clean >> i & 1)
        masks[a, b] = clean
    faces = sum((masks[xs[0], b] & masks[xs[1], b] &
                 masks[xs[0], c] & masks[xs[1], c]).bit_count()
                for b, c in combinations(ys, 2))
    return raw, kept, len(bins), faces, 4*faces


def votes(lines):
    scores = Counter()
    for t in range(4):
        for j in range(19):
            def vote(line):
                def sign(a, k):
                    return 2*((line[a] >> (j+k)) & 1)-1
                first = (sign(0, 0)+sign(2, 0))*(sign(1, 0)+sign(3, 0))
                second = 4*sign(t % 2, 1)*sign(t % 2+2, 1)
                return first+second

            v = list(map(vote, lines))
            for u in v:
                scores[1, (u > 0)-(u < 0)] += 1
            total = sum(v)
            scores[3, (total > 0)-(total < 0)] += 1
    distance = sum((a ^ b).bit_count() for line in lines for a, b in combinations(line, 2))
    return (*(scores[k, i] for k in (3, 1) for i in (1, 0, -1)), distance)


def rows():
    words = catalog()
    for step, seq in sorted(starts(words).items()):
        choices = list(patterns(step, seq))
        ok = [(z, y, x) for x, y, z, good in choices if good]
        if not ok:
            continue
        z, y, x = min(ok)
        six = shared(words, x, y, z, step)
        lines = [[words[(x+c+t*step) % MOD] for t in range(4)] for c in (0, y, z)]
        yield (step, len(seq), len(choices), len(ok), x, y, z, *six,
               *support(x, step, y, z, six), *votes(lines))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
