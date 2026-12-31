"""Summarize the frozen list tests. All threshold decisions use integers."""

import sys
from math import fsum
from pathlib import Path

from ten_intersections import read, save

FRESH = ("88", "92", "96")
RUNS = FRESH + ("reference",)
LEVELS = ("two", "five", "ten", "raw")


def fmt(q):
    return format(q, ".12g")


def distribution(run, group, kind, matched, rows):
    out = []
    for level in LEVELS:
        eligible = [r for r in rows if r["lists"]]
        lists = sum(r["lists"] for r in eligible)
        success = sum(r[level] for r in eligible)
        p = sorted(r[level] / r["lists"] for r in eligible)
        n = len(p)
        bins = [0] * 7
        for r in eligible:
            k, d = r[level], r["lists"]
            j = sum(
                (k > 0, 100 * k >= d, 10 * k >= d, 2 * k >= d, 4 * k >= 3 * d, k == d)
            )
            bins[j] += 1
        out.append(
            {
                "run": run,
                "part": group,
                "type": kind,
                "matched": matched,
                "level": level,
                "anchors": len(rows),
                "undefined": len(rows) - n,
                "lists": lists,
                "success": success,
                "pooled": fmt(success / lists) if lists else "",
                "mean": fmt(fsum(p) / n) if n else "",
                "median": fmt(p[(n - 1) // 2]) if n else "",
                "p90": fmt(p[(9 * n - 1) // 10]) if n else "",
                "max": fmt(p[-1]) if n else "",
                **dict(
                    zip(
                        ("zero", "to01", "to10", "to50", "to75", "to100", "full"),
                        bins,
                        strict=True,
                    )
                ),
            }
        )
    return out


def summarize(run, root):
    rows = read(root / run / "coverage.csv")
    out = []
    for matched in (1, 0):
        for c in range(0 if matched else 1, 4):
            base = [r for r in rows if (r["type"], r["matched"]) == (c, matched)]
            for group, pool in [
                ("all", base),
                ("high", [r for r in base if r["high"]]),
                ("low", [r for r in base if not r["high"]]),
                ("prefix0", [r for r in base if r["prefix"] == 0]),
                ("prefix1", [r for r in base if r["prefix"] == 1]),
            ]:
                out.extend(distribution(run, group, c, matched, pool))
    return out


def larger(a, b):
    if not a["lists"] or not b["lists"]:
        return None
    return a["success"] * b["lists"] > b["success"] * a["lists"]


def conjunction(items):
    items = list(items)
    return False if False in items else None if None in items else True


def forecasts(rows, root):
    idx = {
        (r["run"], r["type"], r["part"], r["level"]): r for r in rows if r["matched"]
    }

    def at(m, c, part="all", level="ten"):
        return idx[str(m), c, part, level]

    states = [r for m in FRESH for r in read(root / m / "ten_states.csv")]
    assert len(states) == 9
    a, b = at(96, 1), at(96, 1, level="raw")
    answers = [
        conjunction(
            9 * r["rows"] <= 20 * r["odd"] <= 11 * r["rows"] if r["rows"] else None
            for r in states
        ),
        all(bool(at(m, c)["lists"]) == (c != 2) for m in FRESH for c in range(4)),
        conjunction(larger(at(96, c), at(88, c)) for c in (0, 1)),
        conjunction([larger(a, at(96, 3)), larger(a, at(96, 1, "high"))]),
        conjunction(
            100 * (r["to100"] + r["full"]) < r["anchors"] - r["undefined"]
            for m in FRESH
            for c in range(4)
            if (r := at(m, c))["lists"]
        ),
        (0 < 10 * (b["success"] - a["success"]) < b["success"])
        if b["success"]
        else None,
    ]
    return [
        {
            "forecast": i,
            "outcome": {True: "pass", False: "fail", None: "inconclusive"}[q],
        }
        for i, q in enumerate(answers, 1)
    ]


def run_all(root):
    summary = [row for run in RUNS for row in summarize(run, root)]
    results = forecasts(summary, root)
    save(root / "summary.csv", summary)
    save(root / "forecasts.csv", results)
    for r in summary:
        if r["matched"] and r["part"] == "all" and r["level"] == "ten":
            print(*r.values())
    print(results)


if __name__ == "__main__":
    run_all(Path(sys.argv[1]))
