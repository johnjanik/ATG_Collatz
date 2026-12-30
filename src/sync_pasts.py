"""Report the preregistered two-cut study. All thresholds and forecasts use integers."""

import csv
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb

from entrance_pasts import POOL, ROWS, read
from entrance_shells import SIDES, orbit, write
from joint_selections import DATA, ROOT, inputs

BUILD = ROOT / "build"
PATHS = BUILD / "sync-paths.csv"
COUNTS = DATA / "sync_counts.csv"
GENUINE = DATA / "sync_genuine.csv"
SUMMARY = DATA / "sync_forecasts.csv"
MODS = (1, 2, 3, 6, 36)


def scan(archive=ROWS):
    with archive.open() as f, COUNTS.open("w") as out:
        subprocess.run([BUILD / "sync_pasts", PATHS], stdin=f, stdout=out, check=True)


def checkpoint(m, n):
    t = 2 * m - 69 * m // 100
    a, c = t // 4, t // 2
    x, w = n, 0
    cuts = []
    for j in range(t):
        if j == a or j == c:
            cuts.append((w, x))
        bit = x % 2
        w += bit
        x = (3 * x + 1) // 2 if bit else x // 2
    return x, w, tuple(cuts)


def genuine():
    # The saved unordered sides include every earlier weight u.
    groups = defaultdict(list)
    rows = []
    for m, i, j in (r.values() for r in read(SIDES)):
        k, l = orbit(m, i)
        key, r = orbit(m, j)
        assert k == key
        if l[1] == r[1]:
            continue
        a, u, p = checkpoint(m, i)
        b, w, q = checkpoint(m, j)
        assert (a, b, u) == (l[1], r[1], w)
        masks = ((1 << m) - 1) & ~((l[4] ^ r[4]) | (l[5] ^ r[5]))
        groups[m, k].append((u, p, q, l[3], r[3], l[4], l[5], masks))
    totals = defaultdict(Counter)
    for (m, k), sides in groups.items():
        for (u, p, q, x, y, a, b, mask), (w, h, g, z, k2, f, j, other) in combinations(
            sides, 2
        ):
            if x in (z, k2) or y in (z, k2):
                continue
            n = 8 * comb(
                (mask & other & ~((a ^ f) | (b ^ j))).bit_count(), (m + 19) // 20
            )
            if not n:
                continue
            totals[m, 0]["all"] += n
            if u != w:
                continue
            t = totals[m, u]
            t["base"] += n
            for M in MODS:
                ok = []
                for idx in (0, 1):
                    ok.append(
                        len({(cut[idx][0], cut[idx][1] % M) for cut in (p, q, h, g)})
                        == 1
                    )
                if M == 6:
                    t["only_a"] += n * ok[0]
                    t["only_c"] += n * ok[1]
                if all(ok):
                    t[str(M)] += n
    fields = ["base", "only_a", "only_c", *map(str, MODS)]
    for m in (37, 38):
        for i, u in sorted(totals):
            if m == i and u:
                t = totals[m, u]
                rows.append([m, u, 0, *(t[k] for k in fields)])
                totals[m, 0].update(t)
        t = totals[m, 0]
        rows.append([m, 0, t["all"], *(t[k] for k in fields)])
        print(m, dict(t), flush=True)
    write(GENUINE, "m u all_u common_u a6 c6 M1 M2 M3 M6 M36", rows)


def counts():
    with COUNTS.open() as f:
        for r in csv.DictReader(f):
            yield {k: v if k == "kind" else int(v) for k, v in r.items()}


def tabulate():
    acc = defaultdict(Counter)
    base = {}
    for row in counts():
        m, v, M, kind = (row[k] for k in ("m", "v", "M", "kind"))
        if kind == "D":
            base[m, v] = F(row["tickets"], row["falling"]) if row["falling"] else F()
        for level in (m, 0):
            d = acc[level, M, kind]
            for k in ("labels", "incidences", "tickets", "live_labels", "core"):
                d[k] += row[k]
            for k in ("largest_label", "max_group", "biggest_core"):
                d[k] = max(row[k], d[k])
            d["prediction"] += base[m, v] * row["falling"]
    report = []
    for (m, M, kind), d in sorted(acc.items()):
        y, h = d["tickets"], d["prediction"]
        report.append(
            [
                m,
                M,
                kind,
                d["labels"],
                d["incidences"],
                d["largest_label"],
                y,
                d["live_labels"],
                d["max_group"],
                d["core"],
                d["biggest_core"],
                str(h.numerator),
                str(h.denominator),
                f"{float(h):.12g}",
                f"{float(y / h):.9g}" if h else "",
            ]
        )
        if not m:
            print(M, kind, y, d["core"], float(h), float(y / h) if h else None)
    write(
        SUMMARY,
        "m M kind labels incidences largest_label tickets live_labels max_group core biggest_core forecast_num forecast_den forecast ratio",
        report,
    )
    j = acc[0, 6, "joint"]["tickets"]
    print(
        "J6/R(D), J6/P6",
        j / acc[0, 0, "D"]["tickets"],
        j / acc[0, 6, "product"]["tickets"],
    )


if __name__ == "__main__":
    # A new archive is generated even if the previous project has a cached copy.
    archive = BUILD / "sync-ambient.csv"
    subprocess.run(
        [BUILD / "entrance_pasts", archive],
        input=inputs(POOL),
        text=True,
        stdout=subprocess.DEVNULL,
        check=True,
    )
    scan(archive)
    tabulate()
    genuine()
