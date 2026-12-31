// Complete small shells. Requires C++17, 64-bit words, unsigned 128-bit
// intermediates and GMP C++ bindings. No graph shortcut unless
// every root state is small, as verified by an integer comparison.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <vector>
using Int = mpz_class;
Int power(const Int &base, int exp) {
  Int val;
  mpz_pow_ui(val.get_mpz_t(), base.get_mpz_t(), exp);
  return val;
}
using U = std::uint64_t;
using W = __uint128_t;
struct Row {
  U x, Y, Z, bits;
  int u;
  bool high;
};
struct Stats {
  std::array<int, 5> counts{};
  int best = 0, start = -1;
  U who = 0;
  void record(U x, int i, int length) {
    if (length > best ||
        (length == best && (!who || x < who || (x == who && i < start)))) {
      best = length;
      start = i;
      who = x;
    }
  }
};
struct Votes {
  int all = 0, odd = 0;
};
struct Census {
  static constexpr int floorSize[4] = {1, 20, 100, 500};
  int m, n, t, k, N = 0, B = 0;
  std::vector<Row> rows;
  std::array<int, 61> need{};
  std::array<W, 128> three{};
  Stats s[8];
  std::vector<Votes> states;
  explicit Census(int m_) : m(m_), n(2 * m), t(3 * m / 4), k(0) {
    three[0] = 1;
    for (unsigned i = 1; i < three.size(); i++)
      three[i] = 3 * three[i - 1]; // cyclic low bits suffice for phases
    for (int i = 1; i <= n; i++) {
      int j = need[i - 1];
      need[i] = j + (three[j] < (W(1) << i));
    }
    while (power(Int(3), 5 * k + 7 * m) < (Int(1) << (20 * m)))
      ++k;
  }
  static W step(W x) { return (x & 1) ? (3 * x + 1) / 2 : x / 2; }
  void grow(int i, U lo, W x, int u) {
    if (i < m) {
      for (int d : {0, 1}) {
        W y = x + d * three[u];
        int a = u + int(y & 1);
        if (a >= need[i + 1])
          grow(i + 1, lo + (U(d) << i), step(y), a);
      }
      return;
    }
    x += three[u];
    for (int j = m; j < n; j++) {
      u += x & 1;
      if (u < need[j + 1] || 5 * u >= 7 * m)
        return;
      x = step(x);
    }
    W Y = x;
    U bits = 0;
    for (int j = 0; j < n; j++) {
      bits |= U(x & 1) << j;
      x = step(x);
    }
    assert((x >> 64) == 0 && (Y >> 64) == 0);
    bool high = __builtin_popcountll(bits) >= k;
    rows.push_back({lo + (U(1) << m), U(Y), U(x), bits, u, high});
    N++;
    B += high;
  }
  int state(int i, int u, int a, int c) const {
    return (((i * 8 + u - need[n]) * (n + 1) + a) * (n + 1) + c);
  }
  int bin(const Row &r, int i, int a) const {
    int den = n + i + 1 - t;
    W num = (W((r.bits >> i) & 1) << (den - 1)) - three[r.u + a] * (r.x >> t);
    return int((num >> (den - 3)) & 7);
  }
  bool count() {
    int sizes[61] = {};
    for (const Row &r : rows)
      ++sizes[r.u];
    int peak = *std::max_element(sizes, sizes + 61);
    bool small = (power(Int(peak), 625) << (4 * m)) < power(Int(N), 625);
    std::cout << m << " S " << N << " high " << B << " largest initial state "
              << peak << " automatic " << small << std::endl;
    if (!small)
      return false;
    states.resize(n * 8 * (n + 1) * (n + 1));
    for (const Row &r : rows) {
      int a = 0, c = 0;
      assert(r.u >= need[n] && r.u - need[n] < 8);
      for (int i = 0; i < n; i++) {
        int bit = (r.bits >> i) & 1;
        auto &z = states[state(i, r.u, a, c)];
        ++z.all;
        z.odd += bit;
        c += (20 * a >= 11 * i);
        a += bit;
      }
    }
    return true;
  }
  void scan(int first, int end) {
    // The low-bit trie lists all lifts of this prefix consecutively.
    int size = end - first;
    assert(size <= 256);
    int a[256] = {}, c[256] = {}, id[256], q[256], bit[256];
    int last[256][256] = {};
    int starts[256][8] = {}, best[256][8] = {};
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < size; ++j) {
        const Row &r = rows[first + j];
        id[j] = state(i, r.u, a[j], c[j]);
        bit[j] = (r.bits >> i) & 1;
        q[j] = bin(r, i, a[j]);
      }
      for (int j = 0; j < size; ++j) {
        const Row &r = rows[first + j];
        bool active = 20 * a[j] >= 11 * i;
        c[j] += active;
        a[j] += bit[j];
        if (!r.high)
          continue;
        const Votes &z = states[id[j]];
        int deg = 0, cut = 0;
        if (active && bit[j] && 20 * z.odd > 11 * z.all) {
          for (int h = 0; h < size; h++)
            if (j != h && id[j] == id[h] && q[j] == q[h] && bit[h]) {
              ++deg;
              cut = std::max(cut, last[j][h]);
              last[j][h] = i + 1;
            }
        }
        for (int v = 0; v < 8; ++v) {
          int &b = starts[j][v];
          if (z.all < floorSize[v / 2] || deg < 1 + v % 2)
            b = i + 1;
          else {
            b = std::max(b, cut);
            int len = i - b + 1;
            best[j][v] = std::max(best[j][v], len);
            s[v].record(r.x, b, len);
          }
        }
      }
    }
    for (int j = 0; j < size; j++)
      for (int v = 0; v < 8; v++)
        for (int l = 1; l <= 4; l++)
          s[v].counts[l] += (best[j][v] >= l);
  }
  void execute(std::ofstream &out) {
    grow(0, 0, 0, 0);
    if (!count())
      return;
    for (int i = 0; i < N;) {
      int end = i + 1;
      while (end < N && ((rows[i].x ^ rows[end].x) & ((U(1) << t) - 1)) == 0)
        ++end;
      scan(i, end);
      i = end;
    }
    for (int v = 0; v < 8; v++) {
      auto &b = s[v];
      out << m << ',' << N << ',' << B << ',' << floorSize[v / 2] << ','
          << 1 + v % 2;
      for (int l = 1; l <= 4; l++)
        out << ',' << b.counts[l];
      out << ',' << b.best << ',' << b.who << ',' << b.start << '\n';
    }
    out.flush();
  }
};
int main() {
  std::ofstream out("runs.csv");
  out << "m,N,high,min_state,min_neighbors,at_least_1,at_least_2,at_least_3,at_"
         "least_4,longest,anchor,first_query\n";
  for (int m = 18; m <= 30; m += 2)
    Census(m).execute(out);
  return !out;
}
