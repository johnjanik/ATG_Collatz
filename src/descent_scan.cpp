// Exact first descent and first multiplicative drop in dyadic ranges.
// The driver supplies ceil(t / log_2(3)) using exact integer powers.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

int main() {
  unsigned bits, depth;
  if (!(std::cin >> bits >> depth) || bits < 2 || bits > 63 || depth == 0 ||
      depth == std::numeric_limits<unsigned>::max())
    return 1;
  std::vector<unsigned> min_odd(depth + 1);
  for (unsigned i = 1; i <= depth; ++i) {
    if (!(std::cin >> min_odd[i]) || min_odd[i] > i)
      return 1;
  }
  using U = std::uint64_t;
  for (unsigned b = 1; b < bits; ++b) {
    U count = 0, missed = 0, unequal = 0, last = 0, first_open = 0, peak = 0,
      at_peak = 0;
    unsigned max_t = 0;
    for (U x = U(1) << b; x < (U(1) << (b + 1)); ++x) {
      U y = x;
      unsigned odd = 0, drop = 0;
      ++count;
      for (unsigned t = 1; t <= depth; ++t) {
        if (y & 1) {
          if (y > (std::numeric_limits<U>::max() - 1) / 3) {
            std::cerr << "Arithmetic limit at start " << x << '\n';
            return 2;
          }
          y = 3 * y + 1;
          ++odd;
        }
        y >>= 1;
        if (y > peak) {
          peak = y;
          at_peak = x;
        }
        if (!drop && odd < min_odd[t])
          drop = t;
        if (y < x) {
          if (!drop)
            return 3;
          unequal += t != drop;
          if (t > max_t) {
            last = x;
            max_t = t;
          }
          break;
        }
        if (t == depth) {
          if (!missed)
            first_open = x;
          ++missed;
        }
      }
    }
    std::cout << b << ',' << count << ',' << missed << ',' << first_open << ','
              << max_t << ',' << last << ',' << unequal << ',' << peak << ','
              << at_peak << '\n';
  }
}
