// Registered short shells and long exact Collatz trajectories.
// Compile with C++17 and link -lgmpxx -lgmp. Positions start at zero.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Big = mpz_class;
using Small = __uint128_t;
using Bits = std::uint64_t;
using RNG = std::mt19937_64;
using Mask = std::vector<int>;
using Masks = std::vector<Mask>;
static constexpr int chunk = 12;
static constexpr int seed = 250310000;
static constexpr int unit = 1 << chunk;

Big large(Small x) {
  Big v = static_cast<unsigned long>(x >> 64);
  v <<= 64;
  return v + static_cast<unsigned long>(x);
}
int pop(Bits x) { return __builtin_popcountll(x); }
struct Table {
  int word, weight;
  unsigned long mult, add, affine;
};
std::array<std::vector<Table>, chunk + 1> words, inverse;

void build() {
  for (int d = 1; d <= chunk; d++) {
    inverse[d].resize(1 << d);
    for (int a = 0; a < (1 << d); a++) {
      unsigned long x = a, p = 1;
      int v = 0;
      for (int i = 0; i < d; i++) {
        if (x & 1) {
          v |= 1 << i;
          p *= 3;
          x = 3 * x + 1;
        }
        x >>= 1;
      }
      Table entry{v, pop(v), p, x, (x << d) - a * p};
      words[d].push_back(entry);
      assert(!inverse[d][v].mult);
      inverse[d][v] = entry;
    }
  }
}
std::vector<int> thresholds(int m) {
  std::vector<int> t(2 * m + 1);
  Big p = 1;
  int k = 0;
  for (int i = 1; i <= 2 * m; i++) {
    if (mpz_sizeinbase(p.get_mpz_t(), 2) <= size_t(i)) {
      p *= 3;
      ++k;
    }
    t[i] = k;
  }
  return t;
}
Mask subset(RNG &rng, int n, int k) {
  Mask pool(n);
  std::iota(pool.begin(), pool.end(), 0);
  for (int i = 0; i < k; i++) {
    Bits d = n - i, v, cutoff = (-d) % d;
    do
      v = rng();
    while (v < cutoff);
    std::swap(pool[i], pool[i + v % d]);
  }
  pool.resize(k);
  return pool;
}

struct Output {
  std::ofstream totals, histogram, masks;
  explicit Output(const std::string &dir)
      : totals(dir + "/sparse_parity_populations.csv"),
        histogram(dir + "/sparse_parity_histograms.csv"),
        masks(dir + "/sparse_parity_masks.csv") {
    if (!totals || !histogram || !masks)
      throw std::runtime_error("output directory");
    totals << "m,kind,batch,proposals,eligible,sum_start_hex,sum_Y_hex,sum_Z_"
              "hex,first_start_hex\n";
    histogram << "m,kind,batch,weight,rows\n";
    masks << "m,kind,batch,mask_id,positions,sign_sum\n";
  }
};
struct Census {
  int m;
  std::string kind;
  int batch;
  long proposals = 0, eligible = 0;
  Big n = 0, y = 0, z = 0, first = 0;
  std::vector<long> histogram, signs;
  Census(int m_, std::string kind_, int batch_, int size)
      : m(m_), kind(kind_), batch(batch_), histogram(2 * m + 1), signs(size) {}
  void record(const Big &a, const Big &b, const Big &c, int w) {
    if (!eligible)
      first = a;
    n += a;
    y += b;
    z += c;
    ++histogram[w];
    ++eligible;
  }
  void save(Output &out, const Masks &list) const {
    const auto prefix =
        std::to_string(m) + "," + kind + "," + std::to_string(batch) + ",";
    out.totals << prefix << proposals << ',' << eligible << ',' << n.get_str(16)
               << ',' << y.get_str(16) << ',' << z.get_str(16) << ','
               << first.get_str(16) << '\n';
    for (int i = 0; i <= 2 * m; i++)
      if (histogram[i])
        out.histogram << prefix << i << ',' << histogram[i] << '\n';
    assert(list.size() == signs.size());
    for (size_t k = 0; k < list.size(); k++) {
      out.masks << prefix << k << ',';
      for (size_t j = 0; j < list[k].size(); j++)
        out.masks << (j ? " " : "") << list[k][j];
      out.masks << ',' << signs[k] << '\n';
    }
    out.histogram.flush();
    out.totals.flush();
    out.masks.flush();
    std::cout << m << " " << kind << " " << batch << " " << eligible << "/"
              << proposals << std::endl;
  }
};

struct Short {
  int m;
  std::vector<int> need;
  std::array<Small, 31> powers;
  std::array<Bits, 60> columns{};
  Census census;
  Masks masks;
  Short(int len)
      : m(len), need(thresholds(len)),
        census(len, "shell", 0, len * (2 * len - 1)) {
    powers[0] = 1;
    for (int i = 1; i <= m; i++)
      powers[i] = 3 * powers[i - 1];
    for (int i = 0; i < 2 * m; i++)
      for (int j = i + 1; j < 2 * m; j++)
        masks.push_back({i, j});
    census.proposals = 1L << m;
  }
  void finish(int count) {
    for (size_t k = 0; k < masks.size(); k++)
      census.signs[k] +=
          count - 2 * pop(columns[masks[k][0]] ^ columns[masks[k][1]]);
    columns.fill(0);
  }
  Small step(Small x) { return (x & 1) ? (3 * x + 1) / 2 : x / 2; }
  void visit(int i, Bits low, Small x, int w) {
    if (i < m) {
      for (Bits d : {0, 1}) {
        Small v = x + d * powers[w];
        int u = w + (v & 1);
        if (u >= need[i + 1])
          visit(i + 1, low + (d << i), step(v), u);
      }
      return;
    }
    x += powers[w];
    for (int t = m; t < 2 * m; t++) {
      w += x & 1;
      if (w < need[t + 1] || 5 * w >= 7 * m)
        return;
      x = step(x);
    }
    Small Y = x;
    int a = 0, h = census.eligible % 64;
    for (int t = 0; t < 2 * m; t++) {
      columns[t] |= Bits(x & 1) << h;
      a += x & 1;
      x = step(x);
    }
    census.record(large(low + (1UL << m)), large(Y), large(x), a);
    if (h == 63)
      finish(64);
  }
  void run(Output &out) {
    visit(0, 0, 0, 0);
    if (census.eligible % 64)
      finish(census.eligible % 64);
    census.save(out, masks);
  }
};

struct Long {
  int m, t, w;
  std::vector<int> need;
  Big factor, modulus, inv;
  std::vector<int> prefix, continuation;
  Long(int m_, int free)
      : m(m_), t(m - free), need(thresholds(m)),
        prefix((t + chunk - 1) / chunk),
        continuation((2 * m + chunk - 1) / chunk) {
    w = need[2 * m] - m / 2 - free / 2;
    mpz_ui_pow_ui(factor.get_mpz_t(), 3, w);
    modulus = Big(1) << t;
    if (!mpz_invert(inv.get_mpz_t(), factor.get_mpz_t(), modulus.get_mpz_t()))
      throw std::logic_error("noninvertible slope");
    inv = modulus - inv;
  }
  bool survives(int i, int w, int code, int d) const {
    if (w >= need[i + d])
      return true;
    for (int k = 0; k < d; k++) {
      w += (code >> k) & 1;
      if (w < need[i + k + 1])
        return false;
    }
    return true;
  }
  bool draw(RNG &rng, Big &n, Big &x) {
    auto zeros = subset(rng, t, t - w);
    std::fill(prefix.begin(), prefix.end(), unit - 1);
    for (int i : zeros)
      prefix[i / chunk] ^= 1 << (i % chunk);
    int a = 0;
    for (int i = 0; i < t; i += chunk) {
      int d = std::min(t - i, chunk);
      int code = prefix[i / chunk] & ((1 << d) - 1);
      if (!survives(i, a, code, d))
        return false;
      a += pop(code);
    }
    assert(a == w);
    Big C = 0, add;
    for (int i = 0; i < t; i += chunk) {
      int d = std::min(t - i, chunk);
      const Table &r = inverse[d][prefix[i / chunk] & ((1 << d) - 1)];
      C *= r.mult;
      add = r.affine;
      add <<= i;
      C += add;
    }
    n = C * inv;
    mpz_fdiv_r_2exp(n.get_mpz_t(), n.get_mpz_t(), t);
    n += Big(1) << m;
    x = n * factor + C;
    assert(mpz_divisible_2exp_p(x.get_mpz_t(), t));
    x >>= t;
    return true;
  }
  void vote(const Big &n, Big x, Census &a, const Masks &masks) {
    int u = w;
    for (int i = t; i < 2 * m; i += chunk) {
      int d = std::min(2 * m - i, chunk);
      const Table &r = words[d][x.get_ui() & ((1 << d) - 1)];
      if (!survives(i, u, r.word, d))
        return;
      u += r.weight;
      if (5 * u >= 7 * m)
        return;
      x >>= d;
      x *= r.mult;
      x += r.add;
    }
    Big Y = x;
    int b = 0;
    for (int i = 0; i < 2 * m; i += chunk) {
      int d = std::min(2 * m - i, chunk);
      const Table &r = words[d][x.get_ui() & ((1 << d) - 1)];
      b += r.weight;
      continuation[i / chunk] = r.word;
      x >>= d;
      x *= r.mult;
      x += r.add;
    }
    a.record(n, Y, x, b);
    for (size_t i = 0; i < masks.size(); ++i) {
      int par = 0;
      for (int j : masks[i])
        par ^= continuation[j / chunk] >> (j % chunk);
      a.signs[i] += 1 - 2 * (par & 1);
    }
  }
  void independent(Output &out) {
    RNG maskgen(seed + 10 * m + 2);
    Masks list;
    for (int i = 0; i < 256; i++)
      list.push_back(subset(maskgen, 2 * m, 2 * (m / 1000)));
    for (int batch = 0; batch < 2; batch++) {
      RNG rng(seed + 10 * m + batch);
      Census a(m, "slice", batch, 256);
      Big n, x;
      while (a.eligible < 8192) {
        ++a.proposals;
        if (draw(rng, n, x))
          vote(n, x, a, list);
      }
      a.save(out, list);
    }
  }
  void families(Output &out) {
    RNG rng(seed + 10 * m + 3);
    for (int batch = 0; batch < 16; batch++) {
      Census a(m, "family", batch, 0);
      Big n, x;
      do
        ++a.proposals;
      while (!draw(rng, n, x));
      for (int v = 0; v < 1024; v++) {
        vote(n, x, a, {});
        n += modulus;
        x += factor;
      }
      a.save(out, {});
    }
  }
};

int main(int argc, char **argv) {
  static_assert(sizeof(unsigned long) >= 8);
  build();
  Output out(argc > 1 ? argv[1] : "data");
  for (int m = 18; m <= 30; m += 2)
    Short(m).run(out);
  for (int m : {1000, 2000, 3000, 4000, 6000, 8000}) {
    Long(m, 0).independent(out);
    Long(m, 10).families(out);
  }
  return !(out.totals && out.histogram && out.masks);
}
