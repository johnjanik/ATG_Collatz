"""Check anchor counts, voting inequalities and two separate numerical estimates."""

import sys
from fractions import Fraction as F
from math import ceil

from anchor_arrays import TESTS
from anchor_cells import CASES, calculate
from anchor_rank import OPTION
from anchor_votes import check_votes
from check_balanced import extended_pressure
from check_compatible import check_binary, price, rates
from check_history import check_anchored, schedule_bounds
from check_increments import read
from check_shared import DL, DU, PL, SIG, entropy, logs
from history_arrays import UNIT


def check_cells():
    table = list(read("anchor_cells"))
    assert table == [calculate(*c) for c in CASES]
    assert sum(row[-3] for row in table) == 385
    assert sum(row[-2] for row in table) == 293
    assert table[4][-3:] == (98, 98, 1)
    assert 8 * (1 - DU) * (DL - F(".947")) > F(".00118")
    assert DU - F(".947") < F(".003")
    assert 1 - PL * entropy(SIG, 0) + SIG * logs(3)[1] - 1 < F(".42")
    assert F(".062083") + F(".42") < F(".5")
    print("Checked nine cell tables, four integer localizations and comparison rates.")


def check_rank():
    assert OPTION == (18, 59750, 20, 208, 7, 64, 131)
    table = rates(OPTION, list(read("anchor_rank")))
    b, y, u = table[208]
    assert b < F(".007771275") < (y - 1) * y**207
    assert y == F("1.003653193") and u < F(".00526084")
    values = price(F(".00526084"))
    assert values == tuple(map(F, ["17.392865", "30.417350", "45.62603"]))
    print("Rank sum, grouping, price", *(float(v) for v in values))


def schedules():
    p = extended_pressure()
    p[2, 6315000, 87] = F(".00172186")
    table = list(read("anchor_arrays"))
    assert [(r, b, u) for r, u, b, _, _ in table] == [
        (r, b, t * 10000) for r, b, tests in TESTS for n, t in tests if n == 9
    ]
    for r, u, b, num, upper in table:
        assert (r, u, b) not in p and 3 <= r < 9 and b <= 12
        t = F(u, 10**7)
        h = (((2 * t) ** r + (2 - 2 * t) ** r) / 2) ** b
        count = 1 << ((r - 1) * b)
        assert 0 < num <= UNIT * count and upper == ceil(h**9 * num / count)
        p[r, u, b] = logs(F(upper, UNIT))[1] / b
    for i in (0, 1):
        scores = schedule_bounds(i, p, "anchor_orders")
        best = min(scores)
        print(
            "Worst schedule, saving, coefficient",
            5 + scores.index(best),
            float(best),
            float(8 - best),
        )
        rate = F(["2.1573819", "2.3064911"][i])
        assert 5 + scores.index(best) == [12, 15][i] and best > rate
        assert 8 - rate < F(["5.84262", "5.69351"][i])
        if i:
            assert 1 + (7 - rate) * (1 - DL) < F("1.23489")
            print("Minimum weight endpoint rate", float(1 + (7 - best) * (1 - DL)))


if __name__ == "__main__":
    check_cells()
    check_rank()
    check_votes()
    schedules()
    if "--binaries" in sys.argv:
        check_binary()
        for r, b in [(3, 4), (4, 3), (5, 3)]:
            check_anchored(r, b, 9)
        print("Checked small arrays against ordered shifts.")
