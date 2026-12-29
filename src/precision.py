"""Recover shared precisions and construct long runs with small boundary gaps.

No randomness is required. Each byte of a SHAKE stream modulo three chooses a tile
for the four reproducible examples. All comparisons are integer comparisons.
"""

import csv
import hashlib
import itertools
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SIZES = (1024, 2048, 4096, 8192)
J = 14
TILES = ((1, 1, 0), (1, 0, 1), (0, 1, 1))


def compose(bits):
    """(odd count, length, translation) for shortcut bits in time order."""
    c = k = s = 0
    for bit in bits:
        if bit:
            c = 3 * c + (1 << s)
            k += 1
        s += 1
    return k, s, c


def lift(bits):
    k, s, c = compose(bits)
    a, b = 3**k, 1 << s
    x = -c * pow(a, -1, b) % b
    y, rem = divmod(a * x + c, b)
    assert not rem
    return x, y, c


def shared(a, b, p, depth):
    for r in range(depth):
        if (a - b) % p:
            return r
        a, b = a // p, b // p
    return depth


def pair_rows():
    words = []
    # Six odd steps in nine divisions, prefix gain > 1 and odd least endpoint.
    for mid in itertools.combinations(range(1, 9), 5):
        places = (0,) + mid + (9,)
        if any(3**j < 1 << s for j, s in enumerate(places[1:], 1)):
            continue
        x, y, c = lift(int(t in places) for t in range(9))
        if y % 2 and y < 3**6:
            words.append(("".join(str(j - i) for i, j in zip(places, places[1:])), x, y, c))
    assert len(words) == 7
    for w, x, y, c in words:
        for v, u, z, f in words:
            r2, r3 = shared(x, u, 2, 9), shared(y, z, 3, 6)
            yield dict(word=w, x=x, y=y, C=c, other=v, x2=u, y2=z, C2=f,
                       reverse_rank=2**(18-r2)*3**6, forward_rank=2**9*3**(12-r3),
                       bits=r2, trits=r3)


def sample(m, index):
    raw = hashlib.shake_256(f"Collatz/{m}/{index}".encode()).digest(m)
    return TILES[0] * J + tuple(b for a in raw for b in TILES[a % 3])


def run_row(m):
    k, r = 2 * (J + m), 3 * (J + m)
    M = k + 10
    n, length, group = M // 1000, 3 * m // 50, 3 * m // 200
    # A=9, B=8, max C=10. Both sufficient inequalities use strict signs.
    assert 170 * 9**group < 1 << length and (10 << r) * 9**(2*group) < 9**m
    for index in itertools.count():
        x, y, _ = lift(sample(m, index))
        assert x >= 3**m // 4
        # Odd inputs at or beyond time r start with x_k. Store their times.
        z = y
        ends = []
        for u in range(length):
            if z % 2:
                ends.append((z, r + u))
                z = 3 * z + 1
            z //= 2
        if len(ends) >= n + 22:
            break
    # Verify a uniform gain floor past the fixed prefix, including trailing zeros.
    assert (9**J) * 8**7 > 2 * 8**J * 9**7
    assert 3**k * 8**7 > 9**7 << (r + length)
    # H = 7x/10. Endpoints at d+i have normalized heights num/den.
    unit = 1 << (m // 2)
    total = 0
    for d in range(M, M+n):
        prev = None
        for i in range(0, 13, 2):
            z, s = ends[d+i-k]
            num, den = z << s, 3**(d+i)
            clock = s - 3*i//2
            assert 1488*d <= 1000*clock <= 1541*d and z < 3**d
            assert den*x < num and 20*num < 21*x*den
            if i:
                a, b = prev
                # H times the gap 3H/P_i (1/A_{d+i-2} - 1/A_{d+i}).
                numer = 147*x*x * 8**(i//2) * (b*num - den*a)
                denom = 100 * 9**(i//2) * a * num
                assert numer > 0
                total += unit * numer // denom
            else:
                assert 9*num*20 > 8*den*21*x
            prev = (num, den)
        assert 10*9**6*num < 21*x*8**6*den and 10*9**7*num > 21*x*8**7*den
    # Enclose E = -log_2(H * mean chain deficit) between successive integers.
    e = (n*unit).bit_length() - total.bit_length()
    if total << e > n*unit:
        e -= 1
    assert 0 < e and total << (e+1) > n*unit > (total+6*n) << e
    assert (1 << (25*e)) > (1 << M) * n**25
    # For H in [.70x, .76x], the first possible crossing switches from
    # x to x_2. The strip between them has length (3/4)(A_{D+2}-A_M).
    z, t = ends[M-k]
    y2, u = ends[M+n+1-k]
    num = 3*((y2 << u) - ((3**(n+1)*z) << t))
    den = 4*3**(M+n+1)
    g = den.bit_length() - num.bit_length()
    if num << g > den:
        g -= 1
    assert num << g < den < num << (g+1)
    assert 9**7 * 100 > 228 * 8**7 and 100*(M+n+12) < x
    return dict(tiles=m, stream=index, depth=M, run=n, divisions=r, extra_bits=length,
                group=group, extra_odds=len(ends), input_bits=x.bit_length(),
                last16=x % 65536, lower_exponent=e, upper_exponent=e+1, strip_exponent=g)


def write(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT / "build"
    write(folder / "precision_pairs.csv", list(pair_rows()))
    write(folder / "precision_runs.csv", [run_row(m) for m in SIZES])
