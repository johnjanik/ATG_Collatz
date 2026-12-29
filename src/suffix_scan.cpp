// Exhaust all odd Syracuse starts up to a cutoff for the odd, least
// positive ternary representatives in the closed speed interval.
// The low-bit tree skips a whole residue class at the first failed prefix.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using U = std::uint64_t;
using Wide = __uint128_t;
int trailing(Wide x) {
  return U(x) ? __builtin_ctzll(U(x)) : 64 + __builtin_ctzll(U(x >> 64));
}
std::string decimal(Wide x) {
  return x < 10 ? std::to_string(U(x)) : decimal(x / 10) + char('0' + x % 10);
}
constexpr int D = 512;
constexpr int S = 812;
struct Row {
  U count = 0, first = 0;
  Wide target = 0;
};
Row cells[D + 1][S + 1];
int bound[D + 1];
U threes[41];
int split;
U limit;
// Optional replay data. This depth is beyond every allowed binary split.
constexpr int replay_depth = 150;
std::ofstream survivors;

void odd_endpoint(U x, Wide y, int d, int s) {
  // For d>40 the height identity and survival imply
  // y/3^d <= (limit+d/3)/2^s < 1, since s>=d.
  if (d < 1 || (d <= 40 && y >= threes[d]))
    return;
  // The checker verifies these rational brackets for d<=512.
  if (10000000LL * s < 14870110LL * d || 10000000LL * s > 15411556LL * d)
    return;
  auto &v = cells[d][s];
  ++v.count;
  if (!v.first || x < v.first) {
    v.first = x;
    v.target = y;
  }
}

void finish(U a, U y, int d) {
  // For each surviving low word T^split(a+2^split u)=y+3^d u.
  // Including one unused final increment, y is below
  // (3/2)^split * (limit + 2^split + 1), which fits 64 bits.
  const U stride = U(1) << split;
  for (U x = a; x <= limit; x += stride, y += threes[d]) {
    int q = d, e = split;
    Wide z = y;
    const int tail = trailing(z);
    e += tail;
    z >>= tail;
    while (e <= bound[q]) {
      if (q == replay_depth && survivors.is_open())
        survivors << x << ',' << e << ',' << decimal(z) << '\n';
      odd_endpoint(x, z, q, e);
      if (q == D)
        throw std::overflow_error("increase the certified depth");
      if (z > (std::numeric_limits<Wide>::max() - 1) / 3)
        throw std::overflow_error("odd step");
      z = 3 * z + 1;
      const int h = trailing(z);
      e += h;
      ++q;
      z >>= h;
    }
  }
}

void tree(U a, U y, int d, int s) {
  if (s == split) {
    finish(a, y, d);
    return;
  }
  // The lift giving an odd next state is unique. The other lift is even.
  for (int bit = 0; bit < 2; ++bit) {
    U x = a + (U(bit) << s), z = y + bit * threes[d];
    if (x > limit)
      continue;
    const int u = z & 1;
    // y_target < 3^d forces x < 2^s by the positive additive term.
    if (u && bit == 0)
      odd_endpoint(x, z, d, s);
    if (s + 1 <= bound[d + u])
      tree(x, (u ? 3 * z + 1 : z) / 2, d + u, s + 1);
  }
}

int main(int argc, char **argv) {
  if (argc != 3 && argc != 4)
    throw std::invalid_argument(
        "usage: suffix_scan cutoff split [survivors.csv]");
  limit = std::stoull(argv[1]);
  split = std::stoi(argv[2]);
  if (limit < 1 || limit > 100000000000ULL || split < 1 || split > 30)
    throw std::invalid_argument("unsupported range");
  for (int d = 0; d <= D; d++)
    bound[d] = 1584962 * d / 1000000;
  threes[0] = 1;
  for (int d = 1; d <= 40; d++)
    threes[d] = 3 * threes[d - 1];
  if (argc == 4) {
    survivors.exceptions(std::ios::failbit | std::ios::badbit);
    survivors.open(argv[3]);
    survivors << "origin,divisions_150,odd_state_150\n";
  }
  tree(0, 0, 0, 0);
  if (survivors.is_open())
    survivors.close();
  std::cout
      << "odd_steps,divisions,count,least_anchor,terminal_at_least_anchor\n";
  for (int d = 1; d <= D; d++)
    for (int s = d; s <= bound[d]; s++) {
      auto &v = cells[d][s];
      if (v.count)
        std::cout << d << ',' << s << ',' << v.count << ',' << v.first << ','
                  << decimal(v.target) << '\n';
    }
}
