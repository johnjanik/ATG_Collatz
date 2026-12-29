"""Audit the single-volume PDF, its guide and selected published numerical inputs.

This deliberately checks the archived tables and witnesses. Reproducing the
large searches from scratch is left to the individual reproduce-* targets.
"""
import csv
import math
import re
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
PDF = ROOT / "output" / "pdf"


def table(name):
    with (ROOT / "data" / (name + ".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def normalize(text):
    text = unicodedata.normalize("NFKC", text)
    return " ".join(text.replace("’", "'").replace("–", "--").split())


def check_guide():
    guide = (ROOT / "note/synthesis-guide.tex").read_text()
    source = (ROOT / "note/synthesis.tex").read_text()
    rev = re.search(r"\\newcommand\{\\rev\}\{([0-9a-f]{40})\}", source)[1]
    entries = re.split(r"\\guidehead\{(\d+)\}\{([\w-]+)\}", guide)
    assert entries[1::3] == [f"{i:02d}" for i in range(1, 68)]
    citations = Counter()
    counts = Counter()
    assert source.count("\n\\step{") == 86
    total_pages = 0
    # These sources use a displayed statement without a short heading, a cross
    # reference, a formula, or a chapter title supplied by the guide.
    paraphrases = {("06", "5"), ("09", "8"), ("17", "6"), ("58", "11"), ("59", "8")}
    for i, slug, body in zip(entries[1::3], entries[2::3], entries[3::3]):
        with pymupdf.open(PDF / (slug + ".pdf")) as doc:
            total_pages += len(doc)
            items = re.findall(r"\\noteitem\{(\w+)\}\{([\w-]+)\}\{(.+)\}\{(\d+)\}", body)
            assert items and len(items) == body.count(r"\noteitem")
            numbers = [int(n) for _, n, _, _ in items if n.isdecimal()]
            assert numbers == list(range(1, len(numbers) + 1)), i
            for kind, number, title, page in items:
                page = int(page)
                assert 0 < page <= len(doc)
                original = normalize(doc[page - 1].get_text())
                if i == "24":
                    assert kind == "Reading" and "Shkredov" in original
                elif i == "25":
                    assert kind == "Theorem" and "Theorem" in original
                else:
                    assert re.search(rf"\b{kind} {number}[ .]", original), (slug, number, page)
                    if (i, number) not in paraphrases and "$" not in title:
                        assert title in original, (slug, number, title, page)
                counts[kind] += 1
                citations[f"/blob/{rev}/output/pdf/{slug}.pdf#page={page}"] += 1
    assert sum(counts.values()) == 705 and counts["Theorem"] == 330 and counts["Reading"] == 1
    print(f"Checked 67 source PDFs ({total_pages} pages), 704 results and the reading note.")

    with pymupdf.open(PDF / "synthesis.pdf") as book:
        toc = book.get_toc()
        assert len(book) == 1 + source.count("\n\\sheet{") + guide.count("\\guidepage{") == 85
        assert [item[2] for item in toc if item[0] == 2] == list(range(2, len(book) + 1))
        assert [item[2] for item in toc if item[0] == 1] == [
            1, 2, 4, 10, 17, 32, 38, 47, 58, 61, 85]
        linked = Counter()
        internal = 0
        for pg in book:
            page_text = pg.get_text()
            assert "??" not in page_text and "\ufffd" not in page_text
            if pg.number:
                assert len(page_text) > 600
                for x0, y0, x1, y1, *_ in pg.get_text("blocks"):
                    assert 60 < x0 < x1 < 552 and 15 < y0 < y1 < 765, (pg.number + 1, x0, y0, x1, y1)
            for link in pg.get_links():
                if "uri" not in link:
                    assert 0 <= link["page"] < len(book), link
                    internal += 1
                    continue
                match = re.search(r"(/blob/[a-f0-9]{40}/output/pdf/.+\.pdf#page=\d+)$", link["uri"])
                if match:
                    linked[match[1]] += 1
                if "/data/" in link["uri"]:
                    assert (ROOT / "data" / link["uri"].split("/")[-1]).is_file(), link
        assert linked == citations, (linked - citations, citations - linked)
        assert internal > 250
        print(f"Checked {len(book)} pages, {internal} internal links, "
              f"{sum(linked.values())} result links and all linked data files.")


def check_tables():
    address = table("address_counts")
    assert [int(row["m"]) for row in address] == list(range(8, 23))
    for r in address:
        mean = int(r["total_words"]) / (1 << int(r["m"]))
        assert math.isclose(float(r["max_over_mean"]), int(r["max"]) / mean)
    assert tuple(map(int, (address[-1]["min"], address[-1]["max"]))) == (19364, 20399)
    assert round(float(address[-1]["normalized_32_root"]), 6) == 1.000455
    moments = next(r for r in table("remainder_cuts")
                   if (r["m"], r["k"], r["h"], r["cut"]) == ("19", "12", "18", "9"))
    assert [int(moments[k + "_T9"]) for k in ("interval", "ternary", "band", "exact")] == [
        679583, 82844, 82735, 12342]
    joint = next(r for r in table("joint_profiles")
                 if (r["cuts"], r["s1"], r["w1"]) == ("1", "10", "9"))
    assert (int(joint["joint"]), int(joint["exact"])) == (1670295680, 2000)
    ratios = sorted(int(r["ratio_e6"]) for r in table("recurring_scores"))
    assert len(ratios) == 220
    assert [round(x / 10**12, 3) for x in ratios[215:218]] == [6.101, 6.513, 6.920]
    seed = table("occupancy_seed")
    upper = sum(int(r["numerator"]) for r in seed)
    assert len(seed) == 26 and upper * 10**11 < 16670257485 * 2**66
    bins = table("bin_occupancy")
    assert [int(r["m"]) for r in bins] == list(range(1, 89))
    assert all(r["target"] == ("4" if r["m"] == "52" else "12") and r["largest"] == "0"
               for r in bins)
    deficit = min(table("average_windows"), key=lambda r: int(r["deficit_units"]))
    assert (deficit["length"], deficit["best_origin"], deficit["deficit_units"]) == (
        "4", "43006996479", "316194478370362")
    assert {r["bits"] for r in table("return_sieve")} == {"43"}
    print("Checked address counts, two collision examples, pattern ranks, the depth-26 "
          "seed, occupancy exclusions, a suffix window and sieve range.")


def check_island():
    # Recompute the 729 footprint independently from the 140 recorded starts.
    cells = defaultdict(Counter)
    starts = table("island_starts")
    assert len(starts) == len({r["n"] for r in starts}) == 140
    assert all(16 * int(r["min_through_74"]) >= int(r["n"]) for r in starts)
    for row in starts:
        x, e, o, count = int(row["n"]), 0, 0, 0
        seen = set()
        while x != 1 and x not in seen:
            seen.add(x)
            if 729 <= e < 1458 and -30 * 729 <= 729 * o - 460 * e < 0:
                cells[e % 729, o % 729][x % 2] += 1
                count += 1
            if x % 2:
                x, o = 3 * x + 1, o + 1
            else:
                x, e = x // 2, e + 1
        assert count == int(row["visits"])
    expected = {(int(r["r2"]), int(r["r3"])): (int(r["even_visits"]), int(r["odd_visits"]))
                for r in table("island_cells")}
    assert {k: (v[0], v[1]) for k, v in cells.items()} == expected
    assert len(cells) == 251 and sum(sum(v.values()) for v in cells.values()) == 3233
    assert sum(len(v) == 2 for v in cells.values()) == 161
    scales = table("island_scales")
    assert [int(row["k"]) for row in scales] == list(range(729, 768))
    assert [int(row["cells"]) for row in scales[-2:]] == [1, 0]
    print("Replayed 140 positive starts and all 3,233 strip visits at k=729.")


def check_latest():
    alpha = math.log2(3)
    clock = 1 / (1 - alpha / 2)
    speeds = [1 / (t - clock) for t in (40, 20)]
    assert [int(v * 1e6) for v in speeds] == [28424, 65871]
    assert [int((1 + v) / alpha * 1e6) for v in speeds] == [648863, 672489]
    prob = 1.0634 / alpha
    exponent = 1 + prob * math.log2(prob) + (1 - prob) * math.log2(1 - prob)
    assert .0860273461 < exponent < .0860273462
    sigma = alpha * clock ** 1.5 / 2

    def cdf(x):
        return .5 * (1 + math.erf(x / (sigma * math.sqrt(2))))

    for row in table("resolution_profiles"):
        t = float(row["D"]) * math.sqrt(20)
        for shift, key in [(0, "plain_peak"), (clock - 1, "minimum_peak")]:
            value = cdf(t - shift) - cdf(-t - shift)
            assert abs(value - float(row[key])) < 1e-12
    scan = table("resolution_scan")
    assert [int(r["bits"]) for r in scan] == list(range(5, 29))
    assert sum(int(r["visits"]) for r in scan) == 933126742
    for row in scan:
        x = n = int(row["first_start"])
        e, y = int(row["last_time"]), int(row["target"])
        assert e < 19 * (int(row["bits"]) - 1)
        seen, w = set(), 0
        for _ in range(e):
            assert x != 1 and x not in seen
            seen.add(x)
            if x % 2:
                x, w = 3 * x + 1, w + 1
                assert x not in seen
                seen.add(x)
            x //= 2
        assert x == y and y not in seen and w == int(row["odd"])
        assert 8 * y < n <= 16 * y <= 2**int(row["bits"])
    assert (scan[-2]["first_start"], scan[-2]["target"]) == ("63728127", "4589716")
    assert abs(446 / math.log2(16 * 4589716) - 17.068520975) < 1e-9
    print("Checked Gaussian profiles, arrival total, 24 shell witnesses and k <= 532 exclusion.")


if __name__ == "__main__":
    check_guide()
    check_tables()
    check_island()
    check_latest()
