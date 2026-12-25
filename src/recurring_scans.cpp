// Histograms of total shortcut weight over the entire binary input circle.
// Each line after m, k and the number of scans contains 8 signed translations.
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

int main() {
  int m, k, n;
  if (!(std::cin >> m >> k >> n) || m < 1 || m > 24 || k < 0 || k > m || n < 1)
    return 1;
  const unsigned Q = 1u << m;
  std::vector<uint8_t> weight(Q), live(Q);
  std::vector<uint64_t> three(m + 1, 1);
  for (int i = 1; i <= m; ++i)
    three[i] = 3 * three[i - 1];
  for (unsigned u = 0; u < Q; ++u) {
    uint64_t x = u;
    int w = 0;
    bool survives = true;
    for (int i = 1; i <= m; ++i) {
      if (x & 1) {
        x = 3 * x + 1;
        ++w;
      }
      x >>= 1;
      survives &= three[w] >= (1ull << i);
    }
    weight[u] = w;
    live[u] = survives;
  }
  while (n--) {
    std::array<unsigned, 8> offset{};
    for (auto &o : offset) {
      int64_t z;
      if (!(std::cin >> z))
        return 2;
      o = static_cast<unsigned>(z) & (Q - 1);
    }
    std::vector<unsigned> hist(9 * m + 1);
    unsigned fixed = 0, admissible = 0;
    for (unsigned u = 0; u < Q; ++u) {
      unsigned sum = weight[u], diff = sum ^ k;
      for (unsigned o : offset) {
        const auto w = weight[(u + o) & (Q - 1)];
        sum += w;
        diff |= w ^ k;
      }
      ++hist[sum];
      if (!diff) {
        ++fixed;
        bool ok = live[u];
        for (unsigned o : offset)
          ok &= live[(u + o) & (Q - 1)];
        admissible += ok;
      }
    }
    std::cout << fixed << ' ' << admissible;
    for (unsigned count : hist)
      std::cout << ' ' << count;
    std::cout << '\n';
  }
}
