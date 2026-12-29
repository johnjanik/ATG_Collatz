"""Check terminal separation also for cross-sample weight comparisons."""

from encode import p, res
from core import BUILD

terminals = set()
starts = set()
for s in "ABCDEF":
    with (BUILD / (s + ".txt")).open() as rows:
        for row in rows:
            _, hi, lo, _ = row.split(maxsplit=3)
            x = (int(hi) << 64) + int(lo)
            r = x % (6**48)
            assert r not in starts
            starts.add(r)
            for t in range(42):
                z = x & 4095
                x = (x >> 12) * p[z] + res[z]
            assert x not in terminals
            terminals.add(x)
    print(
        s,
        len(terminals),
        "distinct terminal values and starting residue classes so far",
        flush=True,
    )
