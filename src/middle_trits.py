"""Join surviving pasts to actual continuations one ternary digit at a time.

The scanner reports all S and the future counts for every occupied residue.
The small paired experiment uses ordered pairs and a single continuation window.
"""

import argparse
import csv
import subprocess
from collections import Counter, defaultdict
from itertools import combinations
from math import fsum, log2, prod, sqrt
from pathlib import Path

from four_block import future_threshold
from joint_selections import DATA, ROOT, inputs
from scatter import limits

SHELLS = range(10, 25)
PAIR_MAX = 16
FIELDS = {
    "suffixes": "m v d b H words largest H_pairs selected distinct tables cells peak longest disjoint",
    "levels": "m v depth modulus width S F H smooth exposure log_R corrected net",
    "shells": "m strata S candidates F H smooth gain log_R corrected q10 q50 q90",
    "pooled": "m v S width F H F_pairs H_pairs F_hits H_hits smooth_pairs smooth_hits",
    "pairs": "m v table matches S width F_pairs H_pairs smooth gain log_R corrected net",
}


def interval(m, v):
    Q, p = 1 << m, 3**v
    lo = (p + Q - 1) // Q
    return lo, p * (3 * (2 * Q - 1) + v) // (3 * Q * Q) + 1


def height(width):
    a = 0
    while 3**a < width:
        a += 1
    return a


def scan(shells=SHELLS):
    return subprocess.run(
        [ROOT / "build/middle_trits"],
        input=inputs(shells),
        text=True,
        capture_output=True,
        check=True,
    ).stdout


def parse(raw):
    past = defaultdict(list)
    future = defaultdict(dict)
    for line in raw.splitlines():
        tag, m, v, *rest = line.split()
        key = int(m), int(v)
        if tag == "P":
            past[key].append(tuple(map(int, rest)))
        else:
            assert tag == "C"
            a, r, f = map(int, rest)
            future[key][a, r] = f
    return past, future


def join_tree(width, past, future):
    """Return smoothed counts, actual-row mean step scores and leaf totals.

    past is a multiset of individual addresses. future[a] gives counts by
    tuples of residues of dimension one or two. Missing zero-past cells at
    positive depths never contribute. The root includes *all* candidates.
    """
    D = height(width)
    dim = len(next(iter(future[0])))
    addressed = Counter(past)
    layers = []
    for a in range(D + 1):
        step = 3**a
        g = Counter()
        for x, n in addressed.items():
            g[x % step] += n
        weights = {}
        for cell, f in future[a].items():
            if f == 0:
                continue
            volume = prod(1 + (width - 1 - r) // step for r in cell)
            p = prod(g[r] for r in cell)
            if p:
                weights[cell] = p * f / volume
        layers.append(weights)

    # At a leaf the denominator is one and f is a zero-one indicator.
    hits = {x: int(w) for x, w in layers[-1].items()}
    levels = [None] * (D + 1)
    total = sum(hits.values())
    levels[D] = (total, total, 0.0, 0.0, 0.0)
    stats = {}
    leaves = hits.copy()
    for a in reversed(range(D)):
        step = 3**a
        parents = defaultdict(list)
        for x, w in layers[a + 1].items():
            cell = tuple(i % step for i in x)
            parents[cell].append((w, hits.get(x, 0)))
        sums = Counter()
        prev = {}
        for x, children in parents.items():
            j = sum(h for _, h in children)
            if not j:
                continue
            prev[x] = j
            w0 = layers[a][x]
            raw = log2(fsum(w for w, h in children) / w0)
            corr = 2 * log2(fsum(sqrt((h / j) * (w / w0)) for w, h in children))
            net = fsum((h / j) * log2((w / w0) * (j / h)) for w, h in children if h)
            assert net <= corr + 1e-10 and corr <= raw + 1e-10
            stats[a, x] = corr
            sums["raw"] += raw * j
            sums["corr"] += corr * j
            sums["net"] += net * j
        hits = prev
        exposure = fsum(layers[a][x] for x in prev)
        levels[a] = (
            fsum(layers[a].values()),
            exposure,
            sums["raw"],
            sums["corr"],
            sums["net"],
        )
    paths = []
    for x, count in leaves.items():
        score = fsum(stats[a, tuple(i % (3**a) for i in x)] for a in range(D))
        paths.extend([score] * count)
    assert len(hits) <= 1 and len(paths) == total
    if total:
        assert (
            abs(fsum(t[-1] for t in levels) / total - log2(total / levels[0][0])) < 1e-8
        )
        assert abs(fsum(paths) - fsum(t[-2] for t in levels)) < 1e-7
        assert fsum(2 ** (-s / 2) for s in paths) <= sqrt(total * levels[0][0]) + 1e-7
    assert dim in (1, 2)
    return levels, paths


def word(y, v, floor, tail):
    w = 0
    mask = [0] * 4
    for j in range(1, len(floor)):
        d = y & 1
        w += d
        if v + w < floor[j]:
            return None
        if j % 2:
            first = d
        else:
            mask[first + 2 * d] |= 1 << (j // 2 - 1)
        y = (3 * y + 1) >> 1 if d else y >> 1
    if w >= tail:
        return tuple(mask), y


def pair_table(x, y):
    return tuple((i & j).bit_count() for i in x for j in y)


def candidates(m, v, past):
    """All ordered candidate pairs for tables with at least one exact join."""
    lo, hi = interval(m, v)
    floor = limits(m)[1]
    tail = future_threshold(m)
    eligible = defaultdict(list)
    for r in past:
        row = word(lo + r, v, floor, tail)
        if row:
            eligible[tuple(x.bit_count() for x in row[0])].append(row)
    targets = {}
    for q, rows in eligible.items():
        tables = {pair_table(x, y) for x, z in rows for y, t in rows if z != t}
        if tables:
            targets[q] = {t: [] for t in tables}
    if not targets:
        return
    groups = defaultdict(list)
    for i in range(hi - lo):
        row = word(lo + i, v, floor, tail)
        if row:
            q = tuple(x.bit_count() for x in row[0])
            if q in targets:
                groups[q].append((i, *row))
    for q, tables in targets.items():
        # With fixed margins the top left 3x3 subtable suffices.
        keys = {
            tuple(t[4 * i + j] for i in range(3) for j in range(3)): t for t in tables
        }
        prefix = {t[:3] for t in keys}
        for i, x, z in groups[q]:
            a, b, c = x[:3]
            for j, y, t in groups[q]:
                if z == t:
                    continue
                left, u, w, _ = y
                start = (
                    (a & left).bit_count(),
                    (a & u).bit_count(),
                    (a & w).bit_count(),
                )
                if start not in prefix:
                    continue
                key = start + (
                    (b & left).bit_count(),
                    (b & u).bit_count(),
                    (b & w).bit_count(),
                    (c & left).bit_count(),
                    (c & u).bit_count(),
                    (c & w).bit_count(),
                )
                if key in keys:
                    tables[keys[key]].append((i, j))
        yield from sorted(tables.items())


def pool(m, v, offsets):
    """Include even those joint tables with no surviving past at either end."""
    lo, hi = interval(m, v)
    floor, tail = limits(m)[1], future_threshold(m)
    past = Counter(offsets)
    groups = defaultdict(list)
    exact = defaultdict(list)
    for r in range(hi - lo):
        item = word(lo + r, v, floor, tail)
        if item:
            masks, _ = item
            q = tuple(i.bit_count() for i in masks)
            groups[q].append(item)
            if r in past:
                exact[q].extend([item] * past[r])

    def count(by_q):
        pairs = hits = size = 0
        for items in by_q.values():
            size += len(items)
            pairs += len(items) ** 2
            colors = [0] * (4 * m)
            terminals = defaultdict(list)
            for masks, z in items:
                terminals[z].append(masks)
                for j, mask in enumerate(masks):
                    while mask:
                        colors[j * m + (mask & -mask).bit_length() - 1] += 1
                        mask &= mask - 1
            hits += sum(k * k for k in colors)
            for rows in terminals.values():
                pairs -= len(rows) ** 2
                if len(rows) == 1:
                    hits -= m
                else:
                    # Subtract by positions rather than enumerating a large merged class.
                    for j in range(m):
                        c = Counter(
                            i
                            for masks in rows
                            for i, x in enumerate(masks)
                            if x >> j & 1
                        )
                        hits -= sum(k * k for k in c.values())
        return size, pairs, hits

    nf, df, cf = count(groups)
    nh, dh, ch = count(exact)
    ratio = len(offsets) ** 2 / (hi - lo) ** 2
    return m, v, len(offsets), hi - lo, nf, nh, df, dh, cf, ch, df * ratio, cf * ratio


def pair_rows(m, v, offsets):
    lo, hi = interval(m, v)
    width = hi - lo
    for table, pairs in candidates(m, v, offsets):
        fut = []
        for a in range(height(width) + 1):
            s = 3**a
            fut.append(Counter((i % s, j % s) for i, j in pairs))
        data, paths = join_tree(width, offsets, fut)
        n, base = len(paths), data[0][0]
        scores = [fsum(x[k] for x in data) / n for k in (2, 3, 4)]
        yield (
            m,
            v,
            ".".join(map(str, table)),
            sum(table[::5]),
            len(offsets),
            width,
            len(pairs),
            n,
            base,
            log2(n / base),
            *scores,
        )


def suffix_row(m, v, rows):
    """Count starts and distinct suffix pairs separately, at the same table and selection."""
    floor, tail = limits(m)[1], future_threshold(m)
    d = (37 * m) // 50
    low = (1 << d) - 1
    groups = defaultdict(list)
    size = Counter()
    for n, y in rows:
        hit = word(y, v, floor, tail)
        if not hit:
            continue
        x = n
        w = 0
        for _ in range(2 * m):
            bit = x & 1
            w = 2 * w + bit
            x = (3 * x + 1) >> 1 if bit else x >> 1
        assert x == y
        masks, z = hit
        groups[tuple(i.bit_count() for i in masks)].append((w, masks, z))
        size[w & low] += 1

    b = (m + 19) // 20
    choices = list(combinations(range(m), b))
    assert b in (1, 2)
    bits = {choice: 1 << i for i, choice in enumerate(choices)}
    pairs = selected = distinct = tables = cells = peak = 0
    longest = disjoint = -1
    for group in groups.values():
        by_table = defaultdict(dict)
        witnesses = defaultdict(list)
        for w, x, z in group:
            for u, y, t in group:
                if z == t:
                    continue
                pairs += 1
                agree = sum(a & c for a, c in zip(x, y))
                if agree.bit_count() < b:
                    continue
                indices = (i for i in range(m) if agree & (1 << i))
                supported = sum(bits[key] for key in combinations(indices, b))
                selected += supported.bit_count()
                # OR combines all witnesses of the same ordered suffix pair
                # without losing the requirement of a single common selection.
                key = pair_table(x, y)
                for left, right, prior in witnesses[key]:
                    if prior & supported:
                        a, c = w ^ left, u ^ right
                        # The last parity is the least significant bit.
                        diff = a | c
                        assert diff  # The first m parity bits identify a shell start.
                        run = (diff & -diff).bit_length() - 1
                        longest = max(longest, run)
                        if len({w, u, left, right}) == 4:
                            disjoint = max(disjoint, run)
                witnesses[key].append((w, u, supported))
                block = by_table[key]
                suffix = (w & low, u & low)
                block[suffix] = block.get(suffix, 0) | supported
        tables += len(by_table)
        for block in by_table.values():
            counts = Counter()
            for support in block.values():
                distinct += support.bit_count()
                while support:
                    bit = support & -support
                    counts[bit] += 1
                    support ^= bit
            cells += len(counts)
            peak = max(peak, max(counts.values()))
    return (
        m,
        v,
        d,
        b,
        sum(size.values()),
        len(size),
        max(size.values(), default=0),
        pairs,
        selected,
        distinct,
        tables,
        cells,
        peak,
        longest,
        disjoint,
    )


def tabulate(raw, pair_max=PAIR_MAX):
    past, census = parse(raw)
    results = {k: [] for k in FIELDS}
    sums, paths = defaultdict(Counter), defaultdict(list)
    for (m, v), rows in sorted(past.items()):
        lo, hi = interval(m, v)
        offsets = [y - lo for n, y in rows]
        width = hi - lo
        assert all(0 <= y < width for y in offsets)
        f = [{} for _ in range(height(width) + 1)]
        for (a, r), count in census.pop((m, v)).items():
            f[a][r,] = count
        accepted = f[0][0,]
        levels, scores = join_tree(width, offsets, f)
        n = len(scores)
        for a, (d, u, l, c, net) in enumerate(levels):
            results["levels"].append(
                (
                    m,
                    v,
                    a,
                    3**a,
                    width,
                    len(rows),
                    accepted,
                    n,
                    d,
                    u,
                    l / max(n, 1),
                    c / max(n, 1),
                    net / max(n, 1),
                )
            )
        s = sums[m]
        s.update(
            {
                "strata": 1,
                "N": len(rows),
                "width": width,
                "F": accepted,
                "smooth": levels[0][0],
                "raw": fsum(x[2] for x in levels),
            }
        )
        paths[m].extend(scores)
        results["suffixes"].append(suffix_row(m, v, rows))
        if m <= pair_max:
            results["pooled"].append(pool(m, v, offsets))
            results["pairs"].extend(pair_rows(m, v, offsets))
    for m, s in sums.items():
        x = sorted(paths[m])
        n = len(x)
        results["shells"].append(
            (
                m,
                s["strata"],
                s["N"],
                s["width"],
                s["F"],
                n,
                s["smooth"],
                log2(n / s["smooth"]),
                s["raw"] / n,
                fsum(x) / n,
                *(x[int(t * (n - 1))] for t in (0.1, 0.5, 0.9)),
            )
        )
    return results


def output(results):
    for name, rows in results.items():
        with (DATA / f"middle_trits_{name}.csv").open("w", newline="") as file:
            wr = csv.writer(file, lineterminator="\n")
            wr.writerow(FIELDS[name].split())
            for line in rows:
                wr.writerow([f"{x:.10f}" if isinstance(x, float) else x for x in line])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path)
    args = parser.parse_args()
    tables = tabulate(args.raw.read_text() if args.raw else scan())
    assert tables["shells"][-1][0] == max(SHELLS)
    output(tables)
    print(
        f"{len(tables['levels'])} levels and {len(tables['pairs'])} ordered joint tables"
    )
