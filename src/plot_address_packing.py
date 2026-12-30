"""Plot the differences behind the three lower bounds in the proof."""

from plot_continuation_summary import (
    GREEN,
    INK,
    MUTED,
    ROOT,
    RUST,
    WIDTH,
    Canvas,
    line,
    text,
)

if __name__ == "__main__":
    c = Canvas(
        str(ROOT / "build/address-packing-plots.pdf"),
        invariant=1,
        pagesize=(WIDTH, 162),
    )
    text(c, 0, 149, "Remaining exponent per m", 10, INK, True)
    text(c, WIDTH, 149, "Selected part     0.69235695", 9, INK, True, "right")
    cut = 0.69235695

    def axis(v):
        return 150 + 1230 * (v - 0.52)

    for x in (0.52, 0.56, 0.60, 0.64, 0.68):
        line(c, axis(x), 22, axis(x), 133)
        text(c, axis(x), 8, f"{x:.2f}", 8, MUTED, align="center")
    line(c, axis(cut), 22, axis(cut), 133, INK, 1)
    for i, (label, value) in enumerate(
        [
            ("Possible suffixes", 0.69),
            ("Rows per address", 0.95 * 0.69),
            ("Rows per suffix", 0.95 * 0.933472 * 0.604),
        ]
    ):
        y = 118 - 38 * i
        text(c, 0, y - 3, label, 9, INK, True)
        line(c, axis(value), y, axis(cut), y, GREEN, 3)
        c.setFillColor(RUST)
        c.circle(axis(value), y, 2.6, fill=1, stroke=0)
        text(c, axis(value), y + 6, f"{value:.6f}", 7.5, MUTED, align="center")
        text(c, WIDTH, y - 3, f"{cut - value:.8f}", 9, GREEN, True, "right")
    c.showPage()
    c.save()
