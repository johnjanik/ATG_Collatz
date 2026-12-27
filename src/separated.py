"""Complete cancellations with failures elsewhere on the reduced-depth graph."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from math import lcm
import sys

from carry_gadgets import parameters
from carry_windows import paths
from divisor_lists import compatible, histogram, layers, masks
from odd_queues import classify

HEADER = ("cancellations", "raw", "common_face", "same_orientation", "same_half_gaps",
          "probability_ppb", "carry_ppb", "cancellation_ppb", "zero_sign_ppb",
          "parity_errors_ppb", "half_gap_errors_ppb", "same_half_gap_mass_ppb",
          "switch_ppb", "even_move_ppb", "mixed_resample_ppb")


def gaps(u):
    # Nine varying odd times. The preceding one from the right is at 25.
    times = [25]+[11+j for j in range(12, -1, -1) if (u >> j) & 1]
    assert len(times) == 10
    return tuple(x-y-1 for x, y in zip(times, times[1:]))


def predictions(indices, inv, code):
    """Weighted majority predictions, breaking ties toward the smaller value."""
    counts = defaultdict(Counter)
    for i in indices:
        for t, z in enumerate(code[i]):
            counts[code[i][:t]][z] += inv[i]
    guess = {prefix: min(c, key=lambda x: (-c[x], x)) for prefix, c in counts.items()}
    for i in indices:
        mistakes = [z != guess[code[i][:t]] for t, z in enumerate(code[i])]
        # Resample the current symbol at the same prefix. A parity switch
        # in this selection necessarily swaps cancellation and carry only.
        changes = []
        for t, z in enumerate(code[i]):
            cell = counts[code[i][:t]]
            changes.append(1-F(cell[z], sum(cell.values())))
        yield (i, sum(mistakes[::2]), sum(mistakes[1::2]),
               sum(changes[::2]), sum(changes[1::2]))


def rows():
    lines = layers()
    faces = masks(lines)
    raw = defaultdict(Counter)
    mass = defaultdict(Counter)
    for u, table in paths().items():
        vs = [v for v in sorted(lines) if v != u and faces[u] & faces[v]
              and compatible(lines[u], lines[v])]
        codes = [tuple(t for z in gaps(v) for t in (z % 2, z//2)) for v in vs]
        direction = [1 if lines[v][0] > lines[u][0] else -1 for v in vs]
        supports = [faces[u] & faces[v] for v in vs]
        sizes = [s.bit_count() for s in supports]
        den = lcm(*sizes)
        inv = [den//f for f in sizes]
        unit = F(1, len(vs)*1014)
        for j, ref in enumerate(table):
            # The reference is independent of the first partner's face.
            selected = {}
            for i, path in enumerate(table):
                _, b, a, t, l = classify(path, ref)
                if not b or not l or a+t:
                    continue
                selected[i] = l
                raw[l]["all"] += 1
                raw[l]["common"] += bool(supports[i] & supports[j])
                raw[l]["orientation"] += direction[i] == direction[j]
                mass[l]["prob"] += unit
                mass[l]["carry"] += b*unit
                mass[l]["cancel"] += l*unit
                zero = sum(x[2] != y[2] and x[1] == 0 for x, y in zip(path, ref))
                mass[l]["zero"] += zero*unit
            seen = set()
            for sign in (-1, 1):
                ids = [i for i in selected if direction[i] == sign]
                if not ids:
                    continue
                for mask, mult in histogram([(0, supports[i]) for i in ids]).items():
                    active = [i for t, i in enumerate(ids) if mask >> t & 1]
                    q = Counter(codes[i][1::2] for i in active)
                    total = sum(inv[i] for i in active)
                    for i, errors, hidden, switch, even in predictions(active, inv, codes):
                        l = selected[i]
                        w = unit*F(mult, sizes[i])
                        mass[l]["parity"] += errors*w
                        mass[l]["half"] += hidden*w
                        mass[l]["switch"] += switch*w
                        mass[l]["even"] += even*w
                        for a in active:
                            _, _, one, two, _ = classify(table[i], table[a])
                            mass[l]["mixed"] += (one+two)*w*F(inv[a], total)
                        if q[codes[i][1::2]] > 1:
                            mass[l]["tie"] += w
                            seen.add(i)
            for i in seen:
                raw[selected[i]]["same"] += 1
    for l in sorted(raw):
        yield (l, *(raw[l][t] for t in ("all", "common", "orientation", "same")),
               *(round(mass[l][t]*10**9) for t in
                 ("prob", "carry", "cancel", "zero", "parity", "half", "tie",
                  "switch", "even", "mixed")))


if __name__ == "__main__":
    if sys.argv[1:] == ["--parameters"]:
        for m in range(8, 35):
            print(m, *parameters(m))
    elif len(sys.argv) == 1:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows())
    else:
        raise SystemExit("usage: separated.py [--parameters]")
