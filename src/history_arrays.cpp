// Exact upper sums on cyclic arrays, normalized by the equal-shift moment.
// With odd row count every translation orbit has one zero-sum representative.
// With even row count instead fix slot zero at zero and sort the rest.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
constexpr U base = U(1) << 50;
constexpr U unit = U(1) << 62;

std::string decimal(Wide n) {
  if (n <= UINT64_MAX)
    return std::to_string(U(n));
  return decimal(n / 10) + char('0' + n % 10);
}

U mul(U a, U b) { return U((Wide(a) * b + (unit - 1)) >> 62); }

U power(U x, int l) {
  U v = unit;
  while (l) {
    if (l & 1)
      v = mul(v, x);
    l >>= 1;
    if (l)
      x = mul(x, x);
  }
  return v;
}

struct Test {
  int l;
  std::array<U, 64> weight{};
  Wide total = 0;
};

struct Array {
  int b, n, r;
  std::vector<Test> tests;
  std::array<int, 10> rows{};
  std::array<unsigned char, 8192> wt{};
  std::array<int, 10> factorial{};
  U mass = 0;

  void evaluate() {
    const int start = (r & 1) ? 0 : 1;
    int multiplicity = factorial[r - start];
    for (int i = start, j; i < r; i = j) {
      j = i + 1;
      while (j < r && rows[j] == rows[i])
        ++j;
      multiplicity /= factorial[j - i];
    }
    mass += multiplicity;
    std::array<unsigned char, 4096> sums{};
    for (int i = 0; i < r; ++i)
      for (int x = 0; x < n; ++x)
        sums[x] += wt[x + rows[i]];
    for (auto &test : tests) {
      U v = 0;
      for (int x = 0; x < n; ++x)
        v += test.weight[sums[x]];
      // Holder bounds the true normalized average by 1.
      U bound = std::min(v, base * n) << (12 - b);
      test.total += Wide(multiplicity) * power(bound, test.l);
    }
  }
  void search(int i, int first, int sum) {
    if (i == r) {
      evaluate();
      return;
    }
    if ((r & 1) && i == r - 1) {
      rows[i] = (-sum) & (n - 1);
      if (rows[i] >= first)
        evaluate();
      return;
    }
    for (int x = first; x < n; ++x) {
      rows[i] = x;
      search(i + 1, x, sum + x);
    }
  }
  void run() {
    factorial[0] = 1;
    for (int j = 1; j <= r; ++j)
      factorial[j] = factorial[j - 1] * j;
    for (int x = 0; x < n; ++x) {
      int y = x;
      for (int j = 0; j < b; ++j) {
        wt[x] += y & 1;
        y = (y & 1) ? (3 * y + 1) / 2 : y / 2;
      }
      wt[n + x] = wt[x];
    }
    search((r & 1) ? 0 : 1, 0, 0);
    assert(mass == (U(1) << (b * (r - 1))));
    for (const auto &test : tests)
      std::cout << decimal(test.total) << '\n';
  }
};

int main() {
  Array a;
  int t;
  if (!(std::cin >> a.r >> a.b >> t) || a.r < 3 || a.r > 9 || a.b < 1 ||
      a.b > 12 || a.b * a.r >= 64 || a.b * (a.r - 1) > 52 || t < 1 || t > 500)
    return 1;
  a.n = 1 << a.b;
  a.tests.resize(t);
  for (auto &test : a.tests) {
    if (!(std::cin >> test.l) || test.l < 1)
      return 1;
    for (int j = 0; j <= a.b * a.r; ++j)
      if (!(std::cin >> test.weight[j]) || test.weight[j] > (base << a.b))
        return 1;
  }
  a.run();
}
