"""Independent forward construction, counts and finite certificates for synchronized cuts."""

import csv
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

from check_shared import PL, PU, entropy, logs
from entrance_pasts import POOL, read
from entrance_shells import SIDES, thresholds
from joint_selections import ROOT
from sync_pasts import GENUINE, MODS, PATHS, SUMMARY, counts


def segment(start, end, m):
    """Map endpoint residues to earlier states by enumerating low input digits forward."""
    width = end - start
    lower = thresholds(m)
    table = defaultdict(lambda: defaultdict(list))
    for n in range(1 << width):
        y, weight, smallest = n, 0, lower[start]
        for i in range(start + 1, end + 1):
            bit = y % 2
            weight += bit
            y = (3 * y + 1) // 2 if bit else y // 2
            smallest = max(smallest, lower[i] - weight)
        base = 3**weight
        table[weight][y % base].append((n, y, smallest))

    def incoming(x, w):
        for d in range(max(w - start, 0), min(w - lower[start], width) + 1):
            base = 3**d
            for n, y, need in table[d].get(x % base, ()):
                if w - d < need:
                    continue
                state = n + ((x - y) // base << width)
                if state > 0 and state % 3:
                    yield state, w - d

    return incoming


def restore(path):
    rows = defaultdict(list)
    for r in read(path):
        m, v, x, z, b, c, *_ = r.values()
        if m in POOL:
            rows[m].append((v, x, z, b, c))
    by = defaultdict(list)
    ref = Counter()
    if PATHS.exists():
        ref.update(tuple(r.values()) for r in read(PATHS))
    for m in POOL:
        t = 2 * m - 69 * m // 100
        a, c = t // 4, t // 2
        top = segment(c, t, m)
        bottom = segment(a, c, m)
        u = thresholds(m)[t]
        for v, x, z, b, f in rows[m]:
            labels = []
            if x % 3:
                for y, w in top(x, u):
                    for p, q in bottom(y, w):
                        labels.append((w, y % 36, q, p % 36))
                        if ref:
                            ref[m, v, x, z, b, f, w, y % 36, q, p % 36] -= 1
            if labels:
                by[m, v].append((x, z, b, f, labels))
    assert not any(ref.values())
    assert sum(map(len, by.values())) == 140255
    assert sum(len(r[-1]) for s in by.values() for r in s) == 322347
    return by


def explicit_core(left, right):
    live = {
        (i, j, k, l)
        for i, j in combinations(left, 2)
        for k, l in combinations(right, 2)
        if {i[1], j[1]}.isdisjoint({k[1], l[1]})
    }
    # Sort-free orientations using both orders, then delete all singletons
    # in parallel. Matching the remaining three rows fixes the suffix pair.
    live = {a + b for t in live for a in (t[:2], t[1::-1]) for b in (t[2:], t[:1:-1])}
    while live:
        projections = Counter((i, t[:i] + t[i + 1 :]) for t in live for i in range(4))
        nxt = {
            t
            for t in live
            if all(projections[i, t[:i] + t[i + 1 :]] >= 2 for i in range(4))
        }
        if nxt == live:
            break
        live = nxt
    return len(live)


def enumerate_sides(m, block, check_peel):
    # Build unordered sides once, then emit all selected letter lists on each.
    groups = defaultdict(list)
    for x, z, b, f in block:
        groups[x % (1 << (69 * m // 100))].append((x, z, b, f))
    total, deg, double = Counter(), Counter(), Counter()
    cells = defaultdict(lambda: defaultdict(set))
    one = (m + 19) // 20
    for addr, g in groups.items():
        for (x, z, b, f), (y, w, u, v) in combinations(g, 2):
            mask = ((1 << m) - 1) & ~((b ^ u) | (f ^ v))
            positions = []
            while mask:
                p = mask & -mask
                positions.append((p, b & p, f & p))
                mask -= p
            for sel in combinations(positions, one):
                total[sel] += 1
                deg[sel, z] += 1
                if w != z:
                    deg[sel, w] += 1
                    double[sel, min(w, z), max(w, z)] += 1
                if check_peel and len(g) >= 3:
                    cells[sel][addr].update(((x, z), (y, w)))

    def pairs(freq):
        return sum(q * (q - 1) // 2 for q in freq.values())

    tickets = 8 * (pairs(total) - pairs(deg) + pairs(double))
    live = 0
    if check_peel:
        for cell in cells.values():
            sides = [v for v in cell.values() if len(v) >= 3]
            for a, b in product(sides, repeat=2):
                if a is not b or len(a) >= 5:
                    live += explicit_core(a, b)
    return tickets, live


def compare(rows):
    stored = {(s["m"], s["v"], s["M"], s["kind"]): s for s in counts()}
    assert len(stored) == len(rows) * 13
    for (m, v), rs in sorted(rows.items()):
        for M in [0, *MODS]:
            kinds = (
                ["D"]
                if not M
                else ["joint", "product"] + (["a", "c"] if M == 6 else [])
            )
            maps = {k: defaultdict(list) for k in kinds}
            for x, z, b, f, paths in rs:
                row = x, z, b, f
                if not M:
                    maps["D"][0].append(row)
                    continue
                joint = {((wc, rc % M), (wa, ra % M)) for wc, rc, wa, ra in paths}
                c, a = map(set, zip(*joint))
                for label in joint:
                    maps["joint"][label].append(row)
                for label in product(c, a):
                    maps["product"][label].append(row)
                if M == 6:
                    for label in a:
                        maps["a"][label].append(row)
                    for label in c:
                        maps["c"][label].append(row)
            for kind, groups in maps.items():
                entry = stored[m, v, M, kind]
                assert len(groups) == entry["labels"]
                assert sum(map(len, groups.values())) == entry["incidences"]
                assert max(map(len, groups.values())) == entry["largest_label"]
                assert (
                    sum(24 * comb(len(g), 4) for g in groups.values())
                    == entry["falling"]
                )
                assert 0 <= entry["core"] <= entry["tickets"]
                check_peel = (kind == "joint" and M in (6, 36)) or m == 19
                s = g = c = 0
                for b in groups.values():
                    if len(b) >= 4:
                        n, h = enumerate_sides(m, b, check_peel)
                        s += n
                        g += n > 0
                        c += h
                assert s == entry["tickets"] and g == entry["live_labels"], (
                    m,
                    v,
                    M,
                    kind,
                    s,
                    g,
                )
                if check_peel:
                    assert c == entry["core"]
        print("Forward labels and independent counts passed", m, v, flush=True)


def genuine():
    table = defaultdict(list)
    for r in read(SIDES):
        m, x, y = r.values()

        def row(n, m=m):
            states = [n]
            for _ in range(4 * m):
                n = n // 2 if n % 2 == 0 else n + (n + 1) // 2
                states.append(n)
            t = 2 * m - 69 * m // 100
            parities = tuple(s % 2 for s in states[:-1])
            word = bytes(
                p * 2 + q
                for p, q in zip(parities[2 * m :: 2], parities[2 * m + 1 :: 2])
            )
            key = (m, sum(parities[: 2 * m]), bytes(sorted(word)))
            cuts = tuple((sum(parities[:i]), states[i]) for i in (t // 4, t // 2, t))
            return key, (word, states[-1], cuts)

        k, l = row(x)
        j, h = row(y)
        assert k == j
        if l[2][2][1] != h[2][2][1]:
            shared = [i for i in range(m) if l[0][i] == h[0][i]]
            table[k].append((l, h, shared))
    totals = defaultdict(Counter)
    for (m, _, _), group in table.items():
        for (a, b, pos), (c, d, _) in combinations(group, 2):
            if {a[1], b[1]} & {c[1], d[1]}:
                continue
            weight = 8 * comb(sum(a[0][i] == c[0][i] == d[0][i] for i in pos), 2)
            if not weight:
                continue
            totals[m, 0]["all_u"] += weight
            cuts = list(zip(a[2], b[2], c[2], d[2]))
            if len({w for w, _ in cuts[2]}) != 1:
                continue
            u = cuts[2][0][0]
            totals[m, u]["common_u"] += weight
            for M in MODS:
                ok = [len({(w, x % M) for w, x in col}) == 1 for col in cuts[:2]]
                if M == 6:
                    totals[m, u]["a6"] += weight * ok[0]
                    totals[m, u]["c6"] += weight * ok[1]
                totals[m, u][f"M{M}"] += weight * all(ok)
    for m, u in list(totals):
        if u:
            totals[m, 0].update(totals[m, u])
    for r in read(GENUINE):
        s = totals.pop((r.pop("m"), r.pop("u")))
        assert all(s[k] == v for k, v in r.items())
    assert not totals
    print(
        "Independent large-shell labels, exact ends and selections passed", flush=True
    )


def forecasts():
    raw = list(counts())
    with SUMMARY.open() as stream:
        for r in csv.DictReader(stream):
            m, M, kind = int(r["m"]), int(r["M"]), r["kind"]
            rs = [e for e in raw if m == 0 or m == e["m"]]
            total = F()
            tickets = core = 0
            for e in rs:
                if e["kind"] != kind or e["M"] != M:
                    continue
                b = next(
                    b
                    for b in rs
                    if (b["m"], b["v"], b["kind"]) == (e["m"], e["v"], "D")
                )
                total += F(e["falling"] * b["tickets"], 24 * comb(b["incidences"], 4))
                tickets += e["tickets"]
                core += e["core"]
            assert total == F(int(r["forecast_num"]), int(r["forecast_den"]))
            assert (tickets, core) == (int(r["tickets"]), int(r["core"]))


def constants():
    lo, hi = logs(3)
    assert PL < 1 / hi < 1 / lo < PU
    beta = F(".933472")
    rt = F(1, 20)
    u = F("1.45") * PU
    assert u - (F("1.31") - u) * 17 / 22 < F(".610")
    d = F(".69")
    k, z = F(".448"), F(".349")
    assert d * entropy(PU, 1) + k * entropy(z / k, 1) + F(".002") > F(".9988")
    assert F(".998") - beta - (1 - (1 - rt) * beta) * F(".45") > F(".0135")
    assert d + lo * z - (1 - lo / 2) * (2 - k) > F(".921")
    assert z + (2 - k) / 2 - F(".0005") > 4 * PU - F("1.4")
    assert F(".14") + lo * F("1.1245") - 2 > -F(".08")
    assert rt + (1 - rt) * (F(1, 4) + (4 * PL - F("2.4")) ** 2 / 2) > F(".29477")
    assert 1 - (F(".898") - F(".61") * (2 - F(9, 8) * lo)) / (F(3, 2) * hi) < F(".69")
    print(
        "Rational enclosures for construction, agreement band and cover margin passed",
        flush=True,
    )


if __name__ == "__main__":
    constants()
    forecasts()
    genuine()
    path = ROOT / "build/sync-ambient.csv"
    if not path.exists():
        from joint_selections import inputs

        subprocess.run(
            [ROOT / "build/entrance_pasts", path],
            text=True,
            input=inputs(POOL),
            stdout=subprocess.DEVNULL,
            check=True,
        )
    compare(restore(path))
