"""Outward rational checks for the estimates on genuine address families."""

from fractions import Fraction as Q

from check_shared import PL, PU, entropy, logs


def main():
    lo, hi = logs(3)
    assert PL < 1 / hi < 1 / lo < PU
    beta, r = Q(".933472"), Q(".05")
    theta = 2 * PL - Q(".7")
    upper = Q("1.977861")
    assert 2 * entropy(theta, 0) < upper
    assert r + (1 - r) * (Q(1, 4) + (2 * theta - 1) ** 2 / 2) > Q(".2947705")
    # Bounds on initial mismatches. Use the larger numerator deduction
    # and the larger denominator in a lower bound.
    a = 2 - Q(9, 8) * lo
    k = Q(3, 2) * hi
    start = Q(".79125")
    short = start - r * upper
    rate = short - Q(".69")
    assert rate == Q(".00235695")
    assert 0 < a and Q("1.4") * hi - 1 < Q("1.219")
    assert (start - r * Q("1.96") - Q(".61") * (1 - r) * a) / k > Q(".23872")
    assert (short - Q(".61") * (1 - r) * a) / k > Q(".23834")
    assert Q(".23834") + Q(".001") > 1 - Q(".76137")
    # ln(2) < .694 by the positive Taylor series for exp(.694).
    x = Q(".694")
    assert 1 + x + x * x / 2 + x**3 / 6 + x**4 / 24 + x**5 / 120 > 2
    assert hi**2 * Q("1.22") * Q(".04") * x / 2 < Q(".207") ** 2
    assert (1 - lo / 2) * Q("1.22") + Q(".207") < Q(".461")
    late = Q(".22") + Q(".219") + Q(".207")
    assert short - late > Q(".046")
    assert Q(".39") * (entropy(Q(".003"), 0) + Q(".003") * hi) < Q(".014")
    assert Q(".001") / Q(".39") < Q(".003")

    # Height cutoff, spacing and two kinds of excluded arithmetic relations.
    old = Q(".79193428") - Q(".0001")
    base = Q(".07") * Q(".949956") + Q(".93") * beta
    assert base - Q(".294") * Q(".48807") < start
    assert base - Q(".293") * Q(".48807") < old
    assert Q(".604") * 4 / 3 < Q("1.31") and Q(".604") < Q(".62")
    assert beta * Q(".74") == Q(".69076928")
    assert short - beta * Q(".74") > 15 * Q(".00003")
    cost = Q(".3975") - (Q(".69") - Q(".294"))
    assert cost == Q(".0015")
    assert rate > cost + max(4 * Q(".0002"), 15 * Q(".00003"))
    assert rate > Q(".00235")
    assert old - r * upper - Q(".69") == Q(".00294123")
    hs = short - (1 - r) * beta * Q(".604")
    assert hs > Q(".1567307") and 2 * hs > Q(".31346")
    assert short - (1 - r) * Q(".69") > Q(".03685")
    assert 2 * (old - r * upper - (1 - r) * beta * Q(".603")) > Q(".31640358")
    assert Q(".79193428") - start == Q(".00068428")

    # Ordinary continuation, with both slope and terminal checks.
    ordinary = Q(".79193428") - 2 * r
    assert entropy(2 * PU - Q(".5"), 1) > Q(".79193428")
    assert lo * (2 * PL - Q(".5")) - 3 * (1 - lo / 2) > 0
    assert Q(".69") * (lo / 2) > Q(".54")
    assert 2 - lo < Q(".416")
    assert ordinary - Q(".69") > Q(".00193")
    assert 1 - (ordinary - Q(".5001") * (1 - r) * a) / k < Q(".753")
    assert r + (1 - r) / 4 == Q(".2875")
    print(
        "Address and suffix counts, agreement band, exclusions and ordinary case passed."
    )


if __name__ == "__main__":
    main()
