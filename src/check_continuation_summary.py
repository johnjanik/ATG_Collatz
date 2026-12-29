"""Check the nine-page summary against the archived source data and papers."""

import csv
import re
from math import comb
from pathlib import Path

import pymupdf

from check_scatter import reference_probability
from four_block import continuations, future_threshold

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "output/pdf/continuation-summary.pdf"


def rows(name):
    with (ROOT / "data" / f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def check_links(doc):
    assert len(doc) == 9
    assert [dest for _, _, dest in doc.get_toc()] == list(range(1, 10))
    source = (ROOT / "note/continuation-summary.tex").read_text()
    revision = re.search(r"\\newcommand\{\\rev\}\{([a-f0-9]{40})\}", source)[1]
    base = f"https://github.com/johnjanik/ATG_Collatz/blob/{revision}/"
    files = set()
    n_links = 0
    for page in doc:
        assert "??" not in page.get_text()
        for x, y, u, v, *_ in page.get_text("blocks"):
            assert 0 <= x <= u <= page.rect.width and 0 <= y <= v <= page.rect.height
        local = set()
        for link in page.get_links():
            n_links += 1
            if "uri" not in link:
                assert 0 <= link["page"] < len(doc)
                local.add(link["page"])
                continue
            assert link["uri"].startswith(base)
            rel, _, page_no = link["uri"][len(base) :].partition("#page=")
            target = ROOT / rel
            assert target.is_file(), target
            if page_no:
                with pymupdf.open(target) as paper:
                    assert 1 <= int(page_no) <= len(paper)
                files.add(target.stem)
        assert {0, 6, 8} <= local
    assert files == {
        "synthesis",
        "critique",
        "proposal",
        "four-block",
        "continuation",
        "run-agreements",
        "scatter",
    }
    print(
        f"Verified nine bookmarks, page boundaries and {n_links} links, including {len(files)} papers."
    )


def check_counts(doc):
    overview = doc[0].get_text()
    data = " ".join(doc[7].get_text().split())
    raw = {int(r["m"]): r for r in rows("four_block_shells")}
    for m in [20, 26, 30, 34]:
        parts = [str(m)]
        for blocks in [3, 4]:
            exact = continuations(m * blocks) / 2 ** ((blocks - 1) * m)
            assert abs(exact - float(raw[m][f"E{blocks}"])) < 1e-7
            parts.extend([f"{int(raw[m][f'H{blocks}']):,}", f"{exact:,.2f}"])
        assert " ".join(parts) in data
    r = raw[34]
    for group in ["low", "high"]:
        a, b = [int(r[f"{group}{i}"]) for i in (2, 4)]
        assert f"{a:,}" in overview and f"{b:,}" in overview
        assert f"{b / a:.2%}" in overview
        assert f"{a / int(r['H2']):.1%}" in overview
        assert f"{b / int(r['H4']):.1%}" in overview
    for key in ["low2", "low_heavy", "low4", "high4", "H4"]:
        assert f"{int(r[key]):,}" in data
    for key in ["heavy_rate", "fair_heavy_rate"]:
        assert f"{float(r[key]):.4%}" in data
    sample = [r for r in rows("scatter_shells") if r["mode"] == "sample"]
    assert len(sample) == 6
    for r in sample:
        m, n, a = map(int, (r["m"], r["eligible"], r["heavy"]))
        k = future_threshold(m)
        assert n == 4096
        fair = 1 - sum(comb(2 * m, i) for i in range(k)) / 2 ** (2 * m)
        assert f"{m} {k} {a} {a / n:.2%} {fair:.2%}" in data
        # The Wilson score interval contains the fair value exactly when
        # that value passes the inverted score test.
        assert (a - n * fair) ** 2 <= 1.96**2 * n * fair * (1 - fair)
    hits = {
        int(r["hits"]): int(r["all_pairs"])
        for r in rows("scatter_runs")
        if r["m"] == "126" and r["k"] == "7"
    }
    assert f"{hits[7] / sum(hits.values()):.2%}" in data
    assert f"{float(reference_probability(126, 7)):.2%}" in data
    print(
        "Verified the shell table, survival fractions, sampled comparisons and seven-run calculation."
    )


if __name__ == "__main__":
    with pymupdf.open(SUMMARY) as doc:
        check_links(doc)
        check_counts(doc)
