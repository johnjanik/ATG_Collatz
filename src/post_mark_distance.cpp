// Exact ordered Hamming histograms via Walsh squares and Krawtchouk sums.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Wide = __int128_t;
using Count = std::int64_t;
using Word = std::uint32_t;

void histogram(int m, char side, const std::vector<Word> &rows) {
  const Word n = 1u << m;
  assert(rows.size() < (1u << 29));
  std::vector<int> counts(n);
  for (Word x : rows) {
    assert(x < n);
    ++counts[x];
  }
  Count identical = 0;
  for (Count c : counts)
    identical += c * c;
  for (Word h = 1; h < n; h *= 2)
    for (Word base = 0; base < n; base += 2 * h)
      for (Word j = base; j < base + h; ++j) {
        const int a = counts[j], b = counts[j + h];
        counts[j] = a + b;
        counts[j + h] = a - b;
      }
  std::vector<Wide> energy(m + 1), answers(m + 1);
  for (Word i = 0; i < n; ++i) {
    const Wide x = counts[i];
    energy[__builtin_popcount(i)] += x * x;
  }
  // Coefficients of (1-X)^j (1+X)^(m-j).
  for (int j = 0; j <= m; ++j) {
    Count prev = 0, val = 1;
    for (int d = 0; d <= m; ++d) {
      answers[d] += energy[j] * val;
      Count next = ((m - 2 * j) * val - (m - d + 1) * prev) / (d + 1);
      prev = val;
      val = next;
    }
  }
  Wide total = 0;
  for (int d = 0; d <= m; ++d) {
    assert(answers[d] >= 0 && answers[d] % n == 0);
    Count v = Count(answers[d] / n);
    if (d == 0)
      assert(v == identical);
    total += v;
    std::cout << side << ' ' << d << ' ' << v << '\n';
  }
  assert(total == Wide(rows.size()) * rows.size());
}

int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  int m = std::stoi(argv[1]), cutoff = std::stoi(argv[2]);
  if (m < 1 || m > 26 || cutoff < 0 || cutoff > m)
    return 2;
  std::vector<Word> u, v;
  Word x, y;
  while (std::cin >> x >> y) {
    u.push_back(x);
    if (__builtin_popcount(x) < cutoff)
      v.push_back(y);
  }
  histogram(m, 'U', u);
  histogram(m, 'V', v);
}
