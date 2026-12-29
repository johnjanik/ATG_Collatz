"""Restore 504 exact shortcut steps in 42 twelve-step blocks."""

from pathlib import Path
from collections import Counter
import sys, csv
from thresholds import low

DIR = Path("inputs")


def compile_tables():
    bits = []
    v = []
    y = []
    floor = [[] for _ in range(42)]
    for r in range(4096):
        x = r
        w = z = 0
        weights = []
        for i in range(12):
            z |= (x & 1) << i
            w += x & 1
            weights.append(w)
            x = (3 * x + 1) // 2 if x & 1 else x // 2
        bits.append(z)
        v.append(w)
        y.append(x)
        for i in range(42):
            floor[i].append(max(low[i * 12 + j + 1] - weights[j] for j in range(12)))
    return bits, v, y, floor


bits, weights, res, floors = compile_tables()
p = [3**w for w in weights]


def encode(s):
    terms = set()
    nrow = 0
    pg = 0
    nh = 0
    with (DIR / (s + ".csv")).open() as fp, open("build/" + s + ".txt", "w") as out:
        for r in csv.DictReader(fp):
            n = (int(r["n_hi"]) << 64) + int(r["n_lo"])
            assert 1 << 126 <= n < 1 << 127
            b = int(r["batch"]) if "batch" in r else nrow % 64
            nrow += 1
            x = n
            w = 0
            good = True
            states = [x % 1296]
            words = []
            past = []
            for j in range(14):
                z = 0
                for a in range(3):
                    i = j * 3 + a
                    u = x & 4095
                    if w < floors[i][u]:
                        assert i >= 21
                        good = False
                    w += weights[u]
                    x = (x >> 12) * p[u] + res[u]
                    z |= bits[u] << (a * 12)
                if j < 7:
                    past.append(w)
                    if j == 6:
                        assert w <= 176
                else:
                    words.append(z)
                states.append(x % 1296)
            if not good:
                assert s in "ABC"
                continue
            h = int(w - past[-1] >= 142)
            assert s in "ABC" or h
            pg += 1
            nh += h
            assert x not in terms
            terms.add(x)
            print(
                b,
                n >> 64,
                n % 2**64,
                past[-1],
                w - past[-1],
                *words,
                *states,
                *past[:-1],
                file=out,
            )
    print(s, nrow, pg, nh, flush=True)


if __name__ == "__main__":
    for tag in sys.argv[1:]:
        encode(tag)
