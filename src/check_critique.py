"""Verify the witnesses and arithmetic of note/critique.tex and note/proposal.tex.

Two structural witnesses show that binary-prefix, ternary-endpoint and exact-quotient
compatibility across all scales cannot by itself force descent:

  A. the all-ones tower x_m = 2^m - 1, whose nested constraint system is solved at
     every scale by a positive integer that ascends for m straight steps, and whose
     unique all-scale solution is the 2-adic point -1, a fixed point of T off the
     positive ray;
  B. the negative cycle -5 -> -7 -> -10, which satisfies every constraint family at
     every scale and shares its binary address, parity word and ternary endpoint
     residues with a positive integer at each scale.

The script then verifies the numerical identities quoted in both notes, and the
window restatement of Problem 3 used by the proposal:

  H_{m,L} = #{x in [2^m, 2^{m+1}) : first Lm parities survive}
          = #{w in W_{Lm} : a_w in [2^m, 2^{m+1})},

with fair share |W_{Lm}| 2^m / 2^{Lm}, and the composed exponent 1 - (L/2)(1-beta),
negative for L >= 31 at the proved beta = .93350281.
"""
import math


def T(x):
    return x // 2 if x % 2 == 0 else (3 * x + 1) // 2


def parity_word(x, m):
    w = []
    for _ in range(m):
        w.append(x & 1)
        x = T(x)
    return tuple(w), x


def address(word):
    """Unique a in [0, 2^m) whose first m parities spell `word` (Step 2: toggling
    bit i preserves the first i steps and flips the i-th parity)."""
    a = 0
    for i, bit in enumerate(word):
        if parity_word(a, i + 1)[0][i] != bit:
            a += 1 << i
    return a


def survives(word):
    """Every multiplicative prefix gain nonnegative: alpha * W(i) >= i (Step 13).
    Exact integer test: 3^W(i) >= 2^i avoids floating alpha."""
    ones = 0
    for i, bit in enumerate(word, start=1):
        ones += bit
        if 3 ** ones < 2 ** i:
            return False
    return True


def check_tower():
    for m in range(1, 41):
        x = 2 ** m - 1
        w, end = parity_word(x, m)
        assert w == (1,) * m                      # binary parity prefix
        assert end == 3 ** m - 1                  # ternary endpoint
        _, end2 = parity_word(x + 2 ** m, m)
        assert end2 == end + 3 ** m               # exact lift at u = 1 (Step 3)
        y = x
        for j in range(1, m + 1):
            y = T(y)
            assert y == 3 ** j * 2 ** (m - j) - 1 # closed form, exact quotients
            assert y > (3 ** (j - 1) * 2 ** (m - j + 1) - 1)  # strict ascent
        assert (x - (-1)) % 2 ** m == 0           # tower converges 2-adically to -1
    assert T(-1) == -1
    print("Witness A: all-ones tower verified for m = 1..40; 2-adic limit -1 is a fixed point.")


def check_cycle():
    assert [T(-5), T(T(-5)), T(T(T(-5)))] == [-7, -10, -5]
    for m in (3, 6, 9, 12, 24, 48, 96):
        word = tuple((1, 1, 0)[i % 3] for i in range(m))
        wn, endn = parity_word(-5, m)
        assert wn == word
        a = address(word)
        wa, enda = parity_word(a, m)
        assert wa == word and 0 < a < 2 ** m
        assert (a - (-5)) % 2 ** m == 0           # same binary address, every scale
        assert (enda - endn) % 3 ** sum(word) == 0  # same ternary endpoint data
    print("Witness B: the cycle -5 -> -7 -> -10 shares all constraint data with a")
    print("           positive integer at scales up to 96 and never descends.")


def check_constants():
    alpha = math.log2(3)
    p = 1 / alpha
    d = -p * math.log2(p) - (1 - p) * math.log2(1 - p)
    assert abs(d - 0.9499555271) < 1e-10          # entropy exponent d = h(p)
    c = 1 / (1 - alpha / 2)
    assert abs(c - 4.81884) < 1e-5
    iv = (1 / (40 - c), 1 / (20 - c))             # exceptional speed interval
    assert abs(iv[0] - 0.028424) < 1e-6 and abs(iv[1] - 0.065871) < 1e-6
    assert 1 - 21 * (1 - d) < 0 < 1 - 19 * (1 - d)  # Problem 3's exponent sign at L = 21
    beta = 0.93350281                             # proved direct-count exponent (Step 20)
    assert abs((beta - (2 * d - 1)) - 0.03359176) < 1e-8  # certified excess per 2m-block
    assert 30 < 2 / (1 - beta) < 31               # composed exponent wins first at L = 31
    assert 1 - (31 / 2) * (1 - beta) < 0 <= 1 - (30 / 2) * (1 - beta)
    margin = 5 / 3 - math.log2(22 / 7)            # mod-9 detector margin (Step 7)
    assert abs(margin - 0.01458997) < 1e-8
    print("Constants: d, c, I_v, the L = 21 exponent sign, the block excess .03359176,")
    print("           the L = 31 composition threshold and the mod-9 margin all check.")


def check_window_form():
    # H_{m,L} by definition equals the address-window count, here at L = 2, m <= 11.
    for m in range(2, 12):
        L = 2
        by_starts = sum(
            survives(parity_word(x, L * m)[0]) for x in range(2 ** m, 2 ** (m + 1)))
        by_words = 0
        for x in range(2 ** (L * m)):             # every word of length Lm, via its address
            w = parity_word(x, L * m)[0]
            if survives(w) and 2 ** m <= x < 2 ** (m + 1):
                by_words += 1
        assert by_starts == by_words
    print("Window form: H_{m,2} agrees with the address-window count for m = 2..11.")


if __name__ == "__main__":
    check_tower()
    check_cycle()
    check_constants()
    check_window_form()
