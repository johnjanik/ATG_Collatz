"""Which keyed triples can belong to a common family on one actual face?"""

import csv
import sys
from collections import defaultdict
from itertools import combinations, product

from rectangle_pairs import HISTORIES, INV, TESTS, D, G, bits, families, lists
from triple_forms import LIMITS, dimension, dot, offsets

SIZES = (2, 3, 4)
COUNTS = ("faces", "bins", "keys", "incidences")
HEADER = ["history", "rows", "columns", "minimum", "height", "size"]
HEADER += [
    name + suffix for suffix in ("", "_0", "_1", "_2", "_all") for name in COUNTS
]


def rectangles(h, keys):
    # Each entry stands for four roots of a single rectangle.
    faces = defaultdict(int)
    for i, (_, levels, cells) in enumerate(keys):
        for y, z in combinations(bits(levels), 2):
            for cell in bits(cells):
                faces[y, z, cell] |= 1 << i
    first, second, middle, rows, cols = lists()
    mid = middle[HISTORIES[h - 1][0]]
    groups = defaultdict(list)
    for (y, z, cell), mask in faces.items():
        row, col = divmod(cell, 30)
        suffix = ((mid * 3**13) << 11) + (
            ((rows[row] * 3**6) + (cols[col] << 11)) << 31
        )
        bins = set()
        for x, w in product(first, (y, z)):
            link = x * 3**30 + (second[w] * G << 4) + suffix
            bins.add((INV * link % D) // G)
        assert len(bins) == 4
        groups[mask].append(bins)
    return [
        (mask, 4 * len(entries), set.union(*entries))
        for mask, entries in groups.items()
    ]


def graphs(coords, keys, height):
    # A color is the full set of conserved normals at this height. It
    # determines a rational span because all normals annihilating the
    # difference of the two triples occur in the test.
    n = len(keys)
    through = [0] * len(coords)
    for i, (tr, _, _) in enumerate(keys):
        for x in tr:
            through[x] |= 1 << i
    zero = [
        ((1 << n) - 1) ^ (through[x] | through[y] | through[z])
        for (x, y, z), _, _ in keys
    ]
    vectors = [
        v for v in product(range(-height, height + 1), repeat=3) if v.count(0) <= 1
    ]
    groups = defaultdict(dict)
    index = defaultdict(list)
    for i, (tr, y, t) in enumerate(keys):
        g = tuple(sorted(coords[k][0] for k in tr))
        assert len(set(g)) == 3
        hits = defaultdict(list)
        row = [(dot(v, g), v) for v in vectors]
        for val, v in row:
            for j, w in index.get(val, ()):
                if (
                    zero[i] >> j & 1
                    and (y & keys[j][1]).bit_count() >= 2
                    and t & keys[j][2]
                ):
                    hits[j].append((v, w))
        for val, v in row:
            index[val].append((i, v))
        for j, pairs in hits.items():
            zero[i] ^= 1 << j
            zero[j] ^= 1 << i
            if any(v != w for v, w in pairs):
                continue
            tag = tuple(v for v, _ in pairs)
            graph = groups[tag]
            graph[i] = graph.get(i, 0) | 1 << j
            graph[j] = graph.get(j, 0) | 1 << i
    # Zero edges between triples that never meet on a rectangle are
    # immaterial. All graphs are restricted to the same mask when used.
    out = [[] for _ in range(3)]
    out[0].append(((1 << n) - 1, zero))
    for tag, graph in groups.items():
        rank = dimension(tag)
        assert rank in (1, 2)
        out[rank].append((sum(1 << i for i in graph), graph))
    return out


def clique(graph, mask, size):
    """Whether the induced subgraph contains a clique of the given size."""
    if size <= 1:
        return bool(mask)
    while mask.bit_count() >= size:
        x = mask & -mask
        mask -= x
        nxt = mask & graph[x.bit_length() - 1]
        if nxt.bit_count() >= size - 1 and clique(graph, nxt, size - 1):
            return True
    return False


def participants(active, colors):
    found = [0] * len(SIZES)
    for support, graph in colors:
        current = active & support
        if current.bit_count() < 2:
            continue
        for i in bits(current):
            partners = current & graph[i]
            for k, size in enumerate(SIZES):
                if partners.bit_count() < size - 1 or not clique(
                    graph, partners, size - 1
                ):
                    break
                found[k] |= 1 << i
    return found


def rows():
    for h in (1, 2):
        for a, b, minimum in TESTS:
            labels, _, _, keys = families(h, a, b, minimum)
            coords = list(offsets(h, labels))
            groups = rectangles(h, keys)
            for height in LIMITS:
                colors = graphs(coords, keys, height)
                stats = [[[0, set(), 0, 0] for _ in range(5)] for _ in SIZES]
                for mask, mult, bins in groups:
                    ranks = [
                        participants(mask, graphs_at_rank) for graphs_at_rank in colors
                    ]
                    for by_rank, (x, y, z) in zip(stats, zip(*ranks)):
                        for counter, chosen in zip(by_rank, (mask, x, y, z, x & y & z)):
                            if chosen:
                                counter[0] += mult
                                counter[1].update(bins)
                                counter[2] |= chosen
                                counter[3] += mult * chosen.bit_count()
                for size, groups_at_size in zip(SIZES, stats):
                    result = [h, a, b, minimum, height, size]
                    for faces, bins, chosen, incidences in groups_at_size:
                        result.extend(
                            (faces, len(bins), chosen.bit_count(), incidences)
                        )
                    yield result


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for row in rows():
        writer.writerow(row)
        sys.stdout.flush()
