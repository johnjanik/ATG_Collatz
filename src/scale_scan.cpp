// Enumerate every odd integer in a bounded interval that survives the
// strict multiplicative prefix test through a prescribed number of odd steps.
// Jump by 12 shortcuts using both the low residue and the least prefix gain.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
// The minus branch applies the same prefix test to magnitudes of
// negative orbits. The step numerator is always positive at odd inputs.
int increment;
constexpr int block = 12;
constexpr int radix = 1 << block;
constexpr int max_depth = 512;
struct Jump {
  int odds;
  int low_odds;
  int low_time;
  int stride;
  int value;
};
std::array<Jump, radix> jump;
std::array<int, max_depth+1> bound;
std::array<U, 30> power3;

void prepare() {
  power3[0] = 1;
  for (int j=1; j<30; ++j) power3[j] = 3*power3[j-1];
  // Verified by exact integer powers in check_scales.py.
  for (int q=0; q<=max_depth; ++q) bound[q] = 1584962*q/1000000;
  for (int r=0; r<radix; ++r) {
    int z=r, d=0, p=0, t=0;
    for (int s=1; s<=block; ++s) {
      if (z & 1) {
        ++d;
        z = 3*z+increment;
      }
      z >>= 1;
      if (power3[d-p] < (U(1) << (s-t))) {
        p = d;
        t = s;
      }
    }
    jump[r] = {d, p, t, int(power3[d]), z};
  }
}

struct Class {
  U first, value;
  int odds;
};
std::vector<Class> prefixes;

void extend(U a, U y, int s, int q, int split, U cap) {
  if (s == split) {
    prefixes.push_back({a, y, q});
    return;
  }
  for (int bit=0; bit<2; ++bit) {
    U x = a+(U(bit)<<s), z = y+bit*power3[q];
    int odd = z & 1;
    if (x <= cap && s+1 <= bound[q+odd])
      extend(x, (odd ? 3*z+increment : z)/2, s+1, q+odd, split, cap);
  }
}

bool survives(U y, int s, int q, int depth) {
  // (3/2)^12 < 130. Switch to the wide scalar loop before any overflow.
  while (q+block < depth && y < (U(1)<<56)) {
    const auto &b = jump[y & (radix-1)];
    if (s+b.low_time > bound[q+b.low_odds]) return false;
    y = b.stride*(y>>block)+b.value;
    s += block;
    q += b.odds;
  }
  Wide z = y;
  while (true) {
    if (z%2) {
      if (q == depth) return true;
      if (z > (~Wide(0)-1)/3) std::abort();
      z = 3*z+increment;
      ++q;
    }
    z >>= 1;
    if (++s > bound[q]) return false;
  }
}

int main(int argc, char **argv) {
  if (argc != 5) throw std::invalid_argument("scale_scan cutoff odd_depth split sign");
  increment = std::stoi(argv[4]);
  if (increment != 1 && increment != -1) throw std::invalid_argument("sign");
  U cap = std::stoull(argv[1]);
  int depth = std::stoi(argv[2]), split = std::stoi(argv[3]);
  if (cap > (U(1)<<40) || split < 1 || split > 28 ||
      depth <= split || depth > max_depth)
    throw std::invalid_argument("unsupported cutoff, depth or split");
  prepare();
  extend(0, 0, 0, 0, split, cap);
  std::vector<U> results;
  #pragma omp parallel
  {
    std::vector<U> local;
    #pragma omp for schedule(dynamic,64)
    for (std::size_t i=0; i<prefixes.size(); ++i) {
      auto p = prefixes[i];
      // All values here, including a final stride increment, are below
      // (3/2)^28 * (2^40+2^28+1), safely inside 64 bits.
      for (U x=p.first, z=p.value; x<=cap; x+=U(1)<<split, z+=power3[p.odds])
        if (survives(z, split, p.odds, depth)) local.push_back(x);
    }
    #pragma omp critical
    results.insert(results.end(), local.begin(), local.end());
  }
  std::sort(results.begin(), results.end());
  std::cout << "origin\n";
  for (U x : results) std::cout << x << '\n';
}
