"""Re-enumerate by exact integers. Rebuild selected graph windows independently."""

from collections import Counter, defaultdict
from pathlib import Path

from sixteen_summary import SHELLS, profiles
from ten_intersections import read


def bracket(x, y=1):
    shift = x.bit_length() - y.bit_length()
    if shift >= 0:
        y <<= shift
    else:
        x <<= -shift
    if x <= y:
        x *= 2
        shift -= 1
    assert y < x <= 2 * y
    return 2 * shift + int(2 * x > 3 * y)


def blocks(p, i, a, bit):
    m = p["m"]
    D = 1 << (2 * m + i + 1 - p["t"] + (bit >= 0))
    r = pow(3, p["r"] + a, D)
    C = (2, 3, 1)[bit]
    groups = defaultdict(lambda: [[], []])
    size = 1 << ((4 * m + 99) // 100)
    maxA = 1
    while (maxA + 1) ** 50 <= 1 << (9 * m):
        maxA += 1
    for g in range(1, p["L"]):
        x = r * g % D
        k = (4 * x + D) // (2 * D)
        delta = x - k * (D // 2)
        gap = D - 8 * C * abs(delta)
        if gap <= 0:
            continue
        u = g // (g & -g)
        while u % 3 == 0:
            u //= 3
        if g // u > maxA:
            continue
        F = (
            8 * gap
            if bit < 0
            else 2 * gap
            if bit == 0
            else 2 * gap + max(0, 2 * gap - D)
        )
        key = (
            g // u,
            u % 36,
            delta < 0,
            bracket(p["L"] - g),
            bracket(gap, 8 * C * D),
            bracket(F, 8 * C * D),
        )
        groups[key][k % 2].append((delta, g))
    out = []
    for plus, minus in groups.values():
        n = min(len(plus), len(minus)) // size
        if not n:
            continue
        P = [x for d, x in sorted(plus)]
        N = [x for d, x in sorted(minus)]
        for j in range(0, n * size, size):
            out.append((P[j : j + size], N[j : j + size]))
    return out


def mark(p, rows, tables, j):
    cells = defaultdict(list)
    w = Counter()
    for x in rows:
        cells[x[0], x[3 + 2 * j]].append(x)
    for c in cells.values():
        scale = 2 * p["L"] // (1 << (len(c) - 1).bit_length())
        for i, x in enumerate(c):
            for y in c[:i]:
                w[x[1] - y[1]] += scale
    mass = sum(w.values())
    code = {}
    small = 1
    while (small + 1) ** 1000 <= 1 << (71 * p["m"]):
        small += 1
    for pos, neg in tables:
        P = sum(w[g] for g in pos if g > small)
        N = sum(w[g] for g in neg)
        for g in pos:
            if not w[g] or g <= small:
                continue
            code[g] = (
                1
                if 1000 * (P - N) <= P + N
                else 2
                if 1000 * w[g] * p["L"] < mass
                else 3
                if 1000 * N >= 997 * len(pos) * w[g]
                else 0
            )
    live = {}
    for c in cells.values():
        d = len(c)
        if d < p["cut"]:
            continue
        assert d <= 10000  # In the selected states a single neighbor suffices.
        for x in c:
            adj = [y for y in c if code.get(abs(x[1] - y[1])) == 0]
            if adj:
                assert all(y[2 + 2 * j] == x[2 + 2 * j] for y in adj)
                live[x] = (d, adj)
    return live, code, mass


def audit(root, m):
    base = root / str(m)
    pop = read(base / "population.csv")
    states = read(base / "states.csv")
    j = 23
    a = max((s for s in states if s["j"] == j), key=lambda s: (s["z0"], -s["a"]))["a"]
    selected = {(s["b"], s["q"]): s for s in states if s["j"] == j and s["a"] == a}
    i = j * 2 * m // 24
    n = 2 * m
    gate = [0]
    for t in range(1, n + 1):
        gate.append(gate[-1] + (3 ** gate[-1] < 1 << t))
    data = iter(profiles(base))
    candidates = {}
    for p in pop:
        f = p["prefix"]
        t = p["t"]
        y = p["xw"]
        assert 0 <= y < 1 << t and t == 3 * m // 4 and p["L"] == 1 << (m - t)
        w = 0
        for h in range(t):
            b = y & 1
            assert b == int(h not in (t - 6 - 2 * f, t - 5 - 2 * f))
            w += b
            assert w >= gate[h + 1]
            y = (3 * y + 1) // 2 if b else y // 2
        R = 3**w
        total = high = sy = sz = 0
        for v in range(p["L"], 2 * p["L"]):
            x = y + R * v
            u = w
            for h in range(t + 1, n + 1):
                if x & 1:
                    x = 3 * x + 1
                    u += 1
                x >>= 1
                if u < gate[h] or u > p["r"]:
                    break
            if u != p["r"] or h < n or u < gate[n]:
                continue
            r = next(data)
            assert r[:3] == (m, f, v)
            sy += x
            total += 1
            for h in range(i):
                if x & 1:
                    x = 3 * x + 1
                    u += 1
                x >>= 1
            if u == p["r"] + a:
                key = [f, v]
                for h in (i, i + 1):
                    D = 1 << (n + h + 1 - t)
                    key.extend([x & 1, 8 * ((x * (D // 2) - v * 3**u) % D) // D])
                    if x & 1:
                        x = 3 * x + 1
                        u += 1
                    x >>= 1
                candidates[tuple(key)] = r
                h0 = i + 2
            else:
                h0 = i
            for h in range(h0, n):
                if x & 1:
                    x = 3 * x + 1
                    u += 1
                x >>= 1
            assert r[3] == u - p["r"]
            high += r[3] >= p["k"]
            sz += x
        assert (total, high, sy, sz) == tuple(
            p[k] for k in ("rows", "high", "sumY", "sumZ")
        )
    assert next(data, None) is None
    p = pop[0]
    first = blocks(p, i, a, -1)
    live, code, mass = mark(p, candidates, first, 0)
    z = len(candidates)
    odd = sum(x[2] for x in candidates)
    flag = 1 << j
    checked = set()
    for b in (0, 1):
        second = blocks(p, i, a, b)
        for q in range(8):
            part = [x for x in live if x[2:4] == (b, q)]
            late, _, m1 = mark(p, part, second, 1)
            if (b, q) not in selected:
                assert not late
                continue
            s = selected[b, q]
            odd1 = sum(x[4] for x in part)
            assert (
                z,
                odd,
                mass,
                len(first),
                len(part),
                odd1,
                m1,
                len(second),
                len(late),
            ) == tuple(
                s[k]
                for k in (
                    "z0",
                    "odd0",
                    "mass0",
                    "groups0",
                    "z1",
                    "odd1",
                    "mass1",
                    "groups1",
                    "marked",
                )
            )
            edges = Counter()
            for x, (d, adj) in late.items():
                checked.add(x)
                r = candidates[x]
                assert bool(r[7] & flag) == (
                    20 * odd > 11 * z and 20 * odd1 > 11 * len(part)
                )
                hist = Counter(code.get(abs(x[1] - y[1]), 4) for y in adj)
                edges.update(hist)
                for h in range(8):
                    assert bool(r[8 + h] & flag) == (
                        hist[h % 4] * (100000 if h < 4 else 100) >= d
                    )
            assert [edges[c] for c in range(5)] == [
                s[k] for k in ("edges0", "edges1", "edges2", "edges3", "other")
            ]
    assert checked == {x for x, r in candidates.items() if r[6] & flag}
    print(
        m,
        "all lifts verified, window",
        j,
        "a =",
        a,
        "checked",
        z,
        "entrances,",
        len(checked),
        "double marks",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for m in SHELLS:
        audit(Path("data/sixteen-windows"), m)
