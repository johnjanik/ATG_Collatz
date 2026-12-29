from pathlib import Path

low = [0]
for t in range(1, 505):
    w = 0
    a, b = (1, t) if t <= 252 else (50, t * 50 - 37 * 126)
    while pow(3, a * w) < 1 << b:
        w += 1
    low.append(w)
Path("build/floors.hpp").write_text(
    "const unsigned low[505]={" + ",".join(map(str, low)) + "};\n"
)
