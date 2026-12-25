"""Compute the probabilities by propagating the actual integer link differences.

The cases are finite examples at lowered depth. They were selected to have
both recurrent exact solutions and false terminal quotients.
"""

import csv
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import prod

from anchor_filters import odd_positions, suffix_data, terminal_depth, terminal_tag
from compatible_middle import constant
from scattered_bins import paths
from shared_digits import parity

CASES = (
    # m, k, h, cuts with cumulative weights, representatives in one bin
    (
        20,
        13,
        6,
        ((10, 7), (20, 13)),
        (431719, 14247, 290415, 252911, 786655, 437023, 106303, 68799, 193055),
    ),
    (
        20,
        13,
        7,
        ((10, 8), (20, 13)),
        (375143, 955483, 544859, 568347, 834287, 699423, 258463, 650175, 1000943),
    ),
    (
        20,
        13,
        8,
        ((7, 6), (20, 13)),
        (305947, 87067, 431719, 34031, 776511, 168895, 725663, 315039, 387775),
    ),
    (
        21,
        14,
        6,
        ((10, 7), (21, 14)),
        (904175, 1341851, 1310703, 1186783, 955359, 1494815, 1126591, 818559, 587135),
    ),
    (
        24,
        16,
        8,
        ((12, 9), (24, 16)),
        (
            12566599,
            7223547,
            4327591,
            13381359,
            15167423,
            14496639,
            4226719,
            16615551,
            829695,
        ),
    ),
)
HEADER = [
    "m",
    "k",
    "h",
    "cut",
    "ones",
    "states",
    "live",
    "terminal",
    "same_bin",
    "bins",
    "trits",
    "first_rejected",
    "raw_live_num",
    "raw_live_den",
    "raw_success_num",
    "raw_success_den",
    "bridge_num",
    "bridge_den",
    "bin_raw_num",
    "bin_raw_den",
    "bin_bridge_num",
    "bin_bridge_den",
]


def diff(values):
    return tuple(v - values[0] for v in values[1:])


def bin_test(m, k, h, gaps, lift):
    """Test the signed labels using just the low ternary digits of the anchor."""
    d = 3**k
    scale = 1 << (m + h)
    assert all(
        (v - scale * delta) % d == 0 for v, delta in zip(lift, gaps, strict=True)
    )
    limit = 2 * ((d + k * d // (3 << m)) >> h) + 1
    g = 1
    while 3 * g <= limit:
        g *= 3
    return g, pow(scale, -1, g), -min(0, *gaps), g - max(0, *gaps)


def solve(cuts, lift, select=None, split=False):
    """Compute counts and two masses. Optionally keep signed bins and loss levels.

    select=(h, gaps) retains zero terminal quotients passing the signed bin
    interval. split=True separates paths by integer local losses in bits.
    """
    m, k = cuts[-1]
    g, scale, lo, hi = (1, 0, 0, 1) if select is None else bin_test(m, k, *select, lift)
    start = {(lift, 0, ()): (1, F(1), F(1))}
    sizes = []
    left = before = 0
    for right, upto in cuts:
        n = right - left
        local = 1 << n
        d, rest = 3 ** (k - before), 3 ** (k - upto)
        inv = pow(-d, -1, local)
        words, wt = suffix_data(n)
        a, b = (1577, 923) if len(lift) == 1 else (1263, 737)
        weights = [a**i * b ** (n - i) for i in range(n + 1)]
        links = [
            constant(w)
            if count == upto - before
            and all(
                3 ** (before + j) >= 1 << (left + i)
                for j, i in enumerate(odd_positions(w, n))
            )
            else None
            for w, count in zip(words, wt, strict=True)
        ]
        assert 3**upto >= 1 << right
        following = {}
        for (state, tag, cell), (size, raw, adjusted) in start.items():
            offsets = tuple(q * inv % local for q in state)
            counts = Counter()
            norm = 0
            for u in range(local):
                xs = (u,) + tuple((u + z) % local for z in offsets)
                norm += prod(weights[wt[x]] for x in xs)
                if any(links[x] is None for x in xs):
                    continue
                changes = diff([links[x] for x in xs])
                out = []
                for q, c in zip(state, changes, strict=True):
                    v, r = divmod(q - rest * c, local)
                    assert r == 0
                    out.append(v)
                low = (tag + scale * (rest * links[u] << left)) % g
                # Charge all local passes, even at the final block. The
                # terminal and label filters do not alter the denominator.
                counts[tuple(out), low] += 1
            passed = sum(counts.values())
            if not passed:
                continue
            chi = F(passed * weights[upto - before] ** (len(lift) + 1), norm)
            level = (chi.denominator // chi.numerator).bit_length() - 1
            dest = cell + (level,) if split else ()
            for (v, low), count in counts.items():
                if right == m:
                    if select is not None and (any(v) or not lo <= low < hi):
                        continue
                    low = 0
                key = (v, low, dest)
                a, b, c = following.get(key, (0, F(), F()))
                part = F(count, passed)
                following[key] = (
                    a + size * count,
                    b + raw * chi * part,
                    c + adjusted * part,
                )
        sizes.append(len(following))
        start = following
        left, before = right, upto
    return {
        (v, cell) if split else v: masses for (v, _, cell), masses in start.items()
    }, sizes


@cache
def survivors(m, k):
    q = 1 << m
    inv = pow(-(3**k), -1, q)
    return {c * inv % q: (w, c) for w, c in paths(m, k)}


def independent(m, k, h, cuts, source):
    data = survivors(m, k)
    Q, D = 1 << m, 3**k
    G = 1
    V = (D + k * D // (3 * Q)) >> h
    while 3 * G <= 2 * V + 1:
        G *= 3
    inv = pow(1 << (m + h), -1, D)
    offsets = diff(source)
    lift = diff([data[v][1] for v in source])
    bins = Counter()
    trits = terminal_depth(m, k)
    false = []
    states = Counter()
    base = diff([data[v][1] * inv % D for v in source])
    assert len({data[v][1] * inv % D // G for v in source}) == 1
    for x in data:
        starts = [x] + [(x + z) % Q for z in offsets]
        if any(v not in data for v in starts):
            continue
        ws, cs = zip(*(data[v] for v in starts))
        if any((w % (1 << t)).bit_count() != l for t, l in cuts for w in ws):
            continue
        ds = diff(cs)
        errors = [a - b for a, b in zip(lift, ds, strict=True)]
        assert all(e % Q == 0 for e in errors)
        states[tuple(e // Q for e in errors)] += 1
        tag = diff([terminal_tag(w, m, trits) for w in ws])
        good = all((a - b) % 3**trits == 0 for a, b in zip(lift, tag, strict=True))
        assert good == (ds == lift)
        if not good:
            false.append(x)
            continue
        ys = [c * inv % D for c in cs]
        if len({y // G for y in ys}) == 1:
            bins[ys[0] // G] += 1
            assert len(set(ys)) == len(ys) and diff(ys) == base
    assert bins and all(abs(a) < G for a in base)
    return states, bins, false, base


def row(case):
    m, k, h, cuts, source = case
    lift = diff([constant(parity(v, m)) for v in source])
    results, sizes = solve(cuts, lift)
    states, bins, false, gaps = independent(*case)
    filtered, _ = solve(cuts, lift, select=(h, gaps), split=True)
    assert len(filtered) == 1
    ((num, bin_raw, bin_bridge),) = filtered.values()
    assert num == sum(bins.values())
    assert {q: a for q, (a, _, _) in results.items()} == dict(states)
    total = sum(states.values())
    live = sum(b for _, b, _ in results.values())
    kept, raw, bridge = results[(0,) * 8]
    assert sizes[0] == 1 and bin_raw == raw * num / kept and bin_bridge == F(num, total)
    assert (
        len(bins) >= 2 and 0 < kept < total and 0 < raw < live <= 1 and 0 < bridge < 1
    )
    return (
        m,
        k,
        h,
        *cuts[0],
        sizes[0],
        total,
        kept,
        sum(bins.values()),
        len(bins),
        terminal_depth(m, k),
        min(false),
        live.numerator,
        live.denominator,
        raw.numerator,
        raw.denominator,
        bridge.numerator,
        bridge.denominator,
        bin_raw.numerator,
        bin_raw.denominator,
        bin_bridge.numerator,
        bin_bridge.denominator,
    )


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for case in CASES:
        writer.writerow(row(case))
        sys.stdout.flush()
