"""Local face recursion from Common choices on complete grids, Sections 12 and 22.

A face is a tuple with -1 at unused axes. pools[face] is a bit mask of
potential companions besides the specified pair. Omit an invalid face.
The method works on small explicit face lists, not the asymptotic 2,000 axes.
"""

from functools import cache
from itertools import combinations, product
from math import perm


def maximal(masks):
    """Maximal sets of a downward-closed family, ignoring sets of size under seven."""
    keep = []
    for m in sorted(set(masks), key=int.bit_count, reverse=True):
        if m.bit_count() >= 7 and not any(m & v == m for v in keep):
            keep.append(m)
    return frozenset(keep)


def intersect(a, b):
    return maximal(x & y for x in a for y in b)


def solve(widths, needs, pools):
    """Return maximal viable pools and the scalar bound on ordered seven-tuples."""
    if len(widths) != len(needs) or any(g <= 0 for g in needs):
        raise ValueError("Give one positive quota per axis")
    faces = list(product(*(range(-1, w) for w in widths)))
    root = (-1,) * len(widths)
    parents, children = {}, {}
    for key in faces:
        parents[key] = []
        children[key] = []
        for i, t in enumerate(key):

            def change(v, i=i, key=key):
                return key[:i] + (v,) + key[i + 1 :]

            if t == -1:
                children[key].append(
                    (needs[i], tuple(change(v) for v in range(widths[i])))
                )
            else:
                parents[key].append(change(-1))

    @cache
    def upper(key):
        n = perm(pools.get(key, 0).bit_count(), 7)
        for g, branch in children[key]:
            weights = sorted((upper(k) for k in branch), reverse=True)
            if len(weights) < g:
                return 0
            n = min(n, min(sum(weights[i:]) // (g - i) for i in range(g)))
        return n

    family = {k: maximal([pools.get(k, 0)]) for k in faces}
    while True:
        update = {}
        for key, current in family.items():
            for k in parents[key]:
                current = intersect(current, family[k])
            for g, branch in children[key]:
                if not current:
                    break
                merged = set()
                for chosen in combinations(branch, g):
                    joint = current
                    for k in chosen:
                        joint = intersect(joint, family[k])
                        if not joint:
                            break
                    merged.update(joint)
                current = maximal(merged)
            update[key] = current
        if update == family:
            return family[root], upper(root)
        family = update
