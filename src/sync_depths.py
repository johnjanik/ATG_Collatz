"""Exploratory collision test of the two trit depths on genuine sides."""

from collections import Counter, defaultdict
from functools import lru_cache

from entrance_pasts import read
from entrance_shells import SIDES, write
from joint_selections import DATA
from sync_pasts import checkpoint

DEPTHS = DATA / "sync_depths.csv"
FIELDS = [
    "pairs",
    "weights",
    "disjoint",
    "a_only",
    "c_only",
    "j1",
    "j2",
    "j3",
    "j4",
    "j5",
    "j6",
    "j7",
    "j8",
    "saturated",
]


@lru_cache(None)
def depth(m, i, w, u):
    # The least j with alpha*j - s_i >= (m+s_t-d)/2.
    return next(
        j for j in range(2 * m) if 3 ** (2 * j) * (1 << (m + 2 * i)) >= 3 ** (2 * w + u)
    )


def tabulate():
    counts = defaultdict(Counter)
    for row in read(SIDES):
        m, x, y = row.values()
        t = 2 * m - 69 * m // 100
        p, u, left = checkpoint(m, x)
        q, v, right = checkpoint(m, y)
        assert (p - q) % (1 << (2 * m - t)) == 0 and u == v
        s = counts[m, int(p == q)]
        s["pairs"] += 1
        if any(w != z for (w, _), (z, _) in zip(left, right)):
            continue
        s["weights"] += 1
        diff = []
        for (w, r), (_, b), i, prev in zip(left, right, (t // 4, t // 2), (0, t // 4)):
            j = depth(m, i, w, u)
            if w < j or 3 ** (w - j) < 1 << prev:
                break
            diff.append((r - b, j))
        if len(diff) < 2:
            continue
        s["disjoint"] += 1
        for name, (delta, j) in zip(("a_only", "c_only"), diff):
            s[name] += delta % 3**j == 0
        for k in range(1, 9):
            s[f"j{k}"] += all(delta % 3**k == 0 for delta, j in diff)
        s["saturated"] += all(delta % 3**j == 0 for delta, j in diff)
    write(
        DEPTHS,
        "m merged " + " ".join(FIELDS),
        [[m, b, *(v[n] for n in FIELDS)] for (m, b), v in sorted(counts.items())],
    )


if __name__ == "__main__":
    tabulate()
