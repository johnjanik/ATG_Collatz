// Exact autocorrelation of 0/1 lift vectors. Evaluate their polynomials on
// a roots-of-unity grid modulo a prime. Zero-padding prevents wraparound.
// Only used to accelerate the large exploratory census and cross-check m=84.
#pragma once
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
namespace pair_count {
using I = uint32_t;
using U = uint64_t;
constexpr I prime = 2013265921, generator = 31;
inline I mul(I a, I b) { return U(a) * b % prime; }
inline I power(I a, I n) {
  I b = 1;
  for (; n; n >>= 1, a = mul(a, a))
    if (n & 1)
      b = mul(a, b);
  return b;
}
inline I add(I a, I b) {
  I y = a + b;
  return y >= prime ? y - prime : y;
}
inline I sub(I a, I b) { return a < b ? a + prime - b : a - b; }

struct Counts {
  int L, n;
  std::vector<I> roots, values, sums;
  U bound = 0;
  explicit Counts(int len) : L(len), n(2 * L), roots(n), values(n), sums(n) {
    assert((prime - 1) % n == 0 && (n & (n - 1)) == 0);
    I w = power(generator, (prime - 1) / n);
    assert(power(w, L) == prime - 1);
    roots[L] = 1;
    for (int i = 1; i < L; i++)
      roots[L + i] = mul(roots[L + i - 1], w);
    for (int i = L - 1; i > 0; i--)
      roots[i] = roots[2 * i];
  }
  // Forward output has reversed frequency digits. If an index has
  // highest set bit h, the negative frequency has index 3*h-1-index.
  void cell(const std::vector<int> &v, I scale) {
    if (v.size() < 2)
      return;
    bound += scale * v.size();
    assert(bound < prime);
    std::fill(values.begin(), values.end(), 0);
    for (int x : v)
      values[x - L] = 1;
    for (int h = L; h; h /= 2)
      for (int j = 0; j < n; j += 2 * h)
        for (int i = 0; i < h; i++) {
          I a = values[j + i], b = values[j + i + h];
          values[j + i] = add(a, b);
          values[j + i + h] = mul(sub(a, b), roots[h + i]);
        }
    for (int i = 0; i < 2; i++)
      sums[i] = add(sums[i], mul(scale, mul(values[i], values[i])));
    for (int h = 2; h < n; h *= 2)
      for (int i = h; i < h + h / 2; i++) {
        int k = 3 * h - 1 - i;
        I term = mul(scale, mul(values[i], values[k]));
        sums[i] = add(sums[i], term);
        sums[k] = add(sums[k], term);
      }
  }
  void finish(std::vector<U> &weights) {
    // Another positive-sign transform inverts a symmetric spectrum
    // up to the factor n.
    for (int h = 1; h < n; h *= 2)
      for (int j = 0; j < n; j += 2 * h)
        for (int i = 0; i < h; i++) {
          I a = sums[j + i], b = mul(sums[j + i + h], roots[h + i]);
          sums[j + i] = add(a, b);
          sums[j + i + h] = sub(a, b);
        }
    I scale = power(n, prime - 2);
    assert(mul(sums[0], scale) == bound && sums[L] == 0);
    for (int g = 1; g < L; g++) {
      assert(sums[g] == sums[n - g]);
      weights[g] = 2 * mul(sums[g], scale);
      assert(weights[g] <= 2 * bound);
    }
  }
};
} // namespace pair_count
