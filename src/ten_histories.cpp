// Exact finite three-query test. C++17, GMP, 64-bit unsigned long.
// Pair weights are scaled by L. No floating-point comparisons.
#include "ten_counts.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using Z = mpz_class;
using U = uint64_t;
using W = __uint128_t;
static_assert(sizeof(unsigned long) == 8);
Z power(unsigned base, int exp) {
  Z z;
  mpz_ui_pow_ui(z.get_mpz_t(), base, exp);
  return z;
}

struct Entry {
  int weight, minimum, multiplier, add;
};
struct Jump {
  int width, mask;
  vector<Entry> table;
  Jump(int start, int stop, const vector<int> &gate) {
    width = min(12, stop - start);
    mask = (1 << width) - 1;
    for (int i = 0; i <= mask; i++) {
      int y = i, a = 0, low = 0, p = 1;
      for (int j = 1; j <= width; j++) {
        if (y & 1) {
          a++;
          p *= 3;
          y = 3 * y + 1;
        }
        y /= 2;
        if (start + j < int(gate.size()))
          low = max(low, gate[start + j] - a);
      }
      table.push_back({a, low, p, y});
    }
  }
  bool advance(Z &y, int &weight) const {
    const auto &s = table[y.get_ui() & mask];
    if (weight < s.minimum)
      return false;
    weight += s.weight;
    y >>= width;
    y *= s.multiplier;
    y += s.add;
    return true;
  }
};

struct Outputs {
  ofstream population, states, cells, hist, anchors;
  explicit Outputs(const string &path)
      : population(path + "/ten_populations.csv"),
        states(path + "/ten_states.csv"), cells(path + "/ten_cells.csv"),
        hist(path + "/ten_gap_weights.csv"), anchors(path + "/ten_paths.csv") {
    population << "m,prefix,t,r,k,xw,L,rows,high,sum_x,sum_Y,sum_Z\n";
    states
        << "m,j,rows,odd,offdiag,positive,negative,arcs_plus,arcs_minus,groups,"
           "unmatched_plus,unmatched_minus,cut,fail1,fail2,fail3,pass\n";
    cells << "m,j,prefix,q,rows,odd,scale,pairs\n";
    hist << "m,j,code,gaps,total_scaled_weight\n";
    anchors << "m,prefix,v,x,Y,Z,a,q0,q1,q2,bits\n";
  }
  void check() {
    for (auto f : {&population, &states, &cells, &hist, &anchors}) {
      f->flush();
      if (!*f)
        throw runtime_error("output error");
    }
  }
};

// Index of each half of (2^e,2^(e+1)] for the positive rational a/b.
int band(W a, W b) {
  assert(a && b);
  int e = 0;
  while (a <= b) {
    a *= 2;
    --e;
  }
  while (a > 2 * b) {
    b *= 2;
    ++e;
  }
  return 2 * e + int(2 * a > 3 * b);
}
struct Candidate {
  int g;
  array<int, 6> key;
  bool minus;
  __int128 delta;
  bool operator<(const Candidate &a) const {
    return tie(key, minus, delta, g) < tie(a.key, a.minus, a.delta, a.g);
  }
};
struct Cell {
  vector<int> lift;
  int odd = 0;
};
struct Test {
  Outputs &out;
  string tmp;
  int m, n, t, L, r, k = 0;
  bool fast = false;
  int first_prefix;
  array<W, 3> phase;
  vector<int> gate;
  vector<Jump> past, future;
  Cell cells[3][2][8];
  Test(int M, Outputs &O, string path, int first = 0)
      : out(O), tmp(path), m(M), n(2 * M), t(3 * M / 4), L(1 << (M - t)),
        r(t - 2 + (n - t) / 2), first_prefix(first) {
    assert(m == 76 || m == 80 || m == 84 || m == 88 || m == 92 || m == 96);
    while (power(3, 5 * k + 7 * m) < power(2, 20 * m))
      k++;
    int a = 0;
    for (int i = 0; i <= n; i++) {
      if (power(3, a) < power(2, i))
        a++;
      gate.push_back(a);
    }
    assert(5 * r < 7 * m && r >= gate[n]);
    for (int i = t; i < n; i += 12)
      past.emplace_back(i, n, gate);
    for (int i = n; i < 2 * n; i += 12)
      future.emplace_back(i, 2 * n, gate);
    W p = 1;
    for (int i = 0; i < r; i++)
      p *= 3;
    for (auto &v : phase) {
      v = p;
      p *= 3;
    }
  }
  void prefix(int f) {
    Z xw = 0, y = 0, p = 1;
    int a = 0;
    for (int i = 0; i < t; i++) {
      bool odd = i != t - 2 - 2 * (first_prefix + f) &&
                 i != t - 1 - 2 * (first_prefix + f);
      if (bool(y.get_ui() & 1) != odd) {
        y += p;
        xw += power(2, i);
      }
      if (odd) {
        p *= 3;
        y = 3 * y + 1;
        a++;
      }
      y >>= 1;
      assert(a >= gate[i + 1]);
    }
    assert(a == t - 2);
    int rows = 0, high = 0;
    Z sx = 0, sy = 0, sz = 0;
    Z Y, Zend, X = xw + power(2, m), dx = power(2, t), base = y + p * L;
    for (int v = L; v < 2 * L; v++, X += dx, base += p) {
      int u = a;
      Y = base;
      bool ok = true;
      for (auto &chunk : past) {
        if (!chunk.advance(Y, u) || u > r) {
          ok = false;
          break;
        }
      }
      if (!ok || u != r)
        continue;
      int total = u;
      Zend = Y;
      for (auto &chunk : future)
        if (!chunk.advance(Zend, total))
          throw runtime_error("future gate");
      ++rows;
      high += total - r >= k;
      sx += X;
      sy += Y;
      sz += Zend;
      int z = Y.get_ui() & 7, q[3] = {-1, -1, -1}, bits = 0;
      for (int j = 0; j < 3; j++) {
        int b = z & 1;
        bits |= b << j;
        // Unsigned wrapping is only used modulo a power of two <= 2^123.
        q[j] = int(((-phase[j] * v) >> (n + j + 1 - t - 3)) & 7) ^ (4 * b);
        auto &cell = cells[j][f][q[j]];
        cell.lift.push_back(v);
        cell.odd += b;
        if (!b || q[j] != 3)
          break;
        z = (3 * z + 1) / 2;
      }
      if (q[1] == 3 && (bits & 3) == 3)
        out.anchors << m << ',' << f << ',' << v << ',' << X << ',' << Y << ','
                    << Zend << ',' << total - r << ',' << q[0] << ',' << q[1]
                    << ',' << q[2] << ',' << bits << '\n';
    }
    out.population << m << ',' << f << ',' << t << ',' << r << ',' << k << ','
                   << xw << ',' << L << ',' << rows << ',' << high << ',' << sx
                   << ',' << sy << ',' << sz << '\n';
    cerr << "m=" << m << " prefix=" << f << " rows=" << rows << " high=" << high
         << endl;
  }

  void query(int j) {
    vector<U> weight(L);
    U mass = 0, rows = 0, odd = 0;
    bool transform = fast && j == 0;
    pair_count::Counts counter(transform ? L : 2);
    for (int f = 0; f < 2; f++)
      for (int q = 0; q < 8; q++) {
        const auto &c = cells[j][f][q];
        const auto &v = c.lift;
        int z = v.size(), denom = 1;
        while (denom < z)
          denom *= 2;
        U scale = z ? L / denom : 0;
        U pairs = U(z) * (z - 1);
        rows += z;
        odd += c.odd;
        mass += scale * pairs;
        out.cells << m << ',' << j << ',' << f << ',' << q << ',' << z << ','
                  << c.odd << ',' << scale << ',' << pairs << '\n';
        if (transform)
          counter.cell(v, scale);
        else
          for (int a = 0; a < z; a++)
            for (int b = a + 1; b < z; b++)
              weight[v[b] - v[a]] += 2 * scale;
      }
    if (transform)
      counter.finish(weight);
    // Gap codes. 0 outside, 1 negative, 2 positive not matched,
    // 3 cut, 4/5/6 first failed comparison, 7 success.
    vector<uint8_t> code(L);
    vector<Candidate> cand;
    cand.reserve(L / (2 * (j == 0 ? 1 : j == 1 ? 3 : 9)) + 10000);
    int e = n + j + 1 - t,
        h = (j == 0   ? 1
             : j == 1 ? 3
                      : 9),
        Amax = 1, small = 1;
    const W D = W(1) << e, half = D / 2;
    const int block = 1 << ((4 * m + 99) / 100);
    assert(block == 16 && m < 100);
    while (power(Amax + 1, 50) <= power(2, 9 * m))
      Amax++;
    while (power(small + 1, 1000) <= power(2, 71 * m))
      small++;
    U plus = 0, minus = 0, np = 0, nm = 0;
    for (int g = 1; g < L; g++) {
      W a = (phase[0] * g) & (D - 1), dist = a & (half - 1);
      bool neg = a >= D / 4 && a < 3 * D / 4;
      bool left = dist >= D / 4;
      if (left)
        dist = half - dist;
      if (dist * 8 * h >= D) {
        assert(weight[g] == 0);
        continue;
      }
      if (neg) {
        code[g] = 1;
        nm++;
        minus += weight[g];
      } else {
        code[g] = 2;
        np++;
        plus += weight[g];
      }
      int unit = g;
      while (!(unit & 1))
        unit /= 2;
      while (unit % 3 == 0)
        unit /= 3;
      int A = g / unit;
      if (A > Amax)
        continue;
      // Dropping the denominator D shifts all dyadic band indices
      // by the same integer within this query.
      W b = 8 * h, x = D - dist * 8 * h;
      W F = j == 0 ? 8 * x : 2 * (x + (x > D / 2 ? x - D / 2 : 0));
      cand.push_back(
          {g,
           {A, unit % 36, band(L - g, 1), int(left), band(x, b), band(F, b)},
           neg,
           left ? -__int128(dist) : __int128(dist)});
    }
    assert(mass == plus + minus);
    sort(cand.begin(), cand.end());
    int groups = 0;
    auto name = tmp + "/" + to_string(m) + "_" + to_string(j);
    ofstream groups_out(name + ".groups");
    for (size_t start = 0, end; start < cand.size(); start = end) {
      size_t middle = start;
      while (middle < cand.size() && cand[middle].key == cand[start].key &&
             !cand[middle].minus)
        middle++;
      end = middle;
      while (end < cand.size() && cand[end].key == cand[start].key)
        end++;
      size_t many = min(middle - start, end - middle) / block;
      for (size_t b = 0; b < many; b++) {
        groups++;
        U pos = 0, neg = 0;
        auto gap = [&](int k, bool negative = false) {
          return cand[(negative ? middle : start) + block * b + k].g;
        };
        for (int k = 0; k < block; k++) {
          int g = gap(k);
          if (g > small)
            pos += weight[g];
          neg += weight[gap(k, true)];
          groups_out << g << ' ' << gap(k, true) << ' ';
        }
        groups_out << '\n';
        for (int k = 0; k < block; k++) {
          int g = gap(k);
          U w = weight[g];
          if (g <= small || !w)
            code[g] = 3;
          else if (999 * pos <= 1001 * neg)
            code[g] = 4;
          else if (W(1000) * w * L < mass)
            code[g] = 5;
          else if (1000 * neg >= 997 * block * w)
            code[g] = 6;
          else
            code[g] = 7;
        }
      }
    }
    U count[8] = {}, scaled[8] = {};
    for (int g = 1; g < L; g++) {
      count[code[g]]++;
      scaled[code[g]] += weight[g];
    }
    out.states << m << ',' << j << ',' << rows << ',' << odd << ',' << mass
               << ',' << plus << ',' << minus << ',' << np << ',' << nm << ','
               << groups << ',' << count[2] << ',' << nm - groups * block;
    for (int c = 3; c <= 7; c++)
      out.states << ',' << count[c];
    out.states << '\n';
    for (int c = 0; c < 8; c++)
      out.hist << m << ',' << j << ',' << c << ',' << count[c] << ','
               << scaled[c] << '\n';
    ofstream raw(name + ".codes", ios::binary),
        weights(name + ".weights", ios::binary);
    raw.write(reinterpret_cast<const char *>(code.data()), L);
    weights.write(reinterpret_cast<const char *>(weight.data()), L * sizeof(U));
    if (!raw || !weights || !groups_out)
      throw runtime_error("scratch output");
    cerr << "  query " << j << " rows=" << rows << " matched groups=" << groups
         << endl;
    out.check();
  }
};
int main(int argc, char **argv) {
  bool fresh = argc == 5 && string(argv[4]) == "coverage";
  if (!fresh && argc != 3 && argc != 4)
    return 1;
  Outputs files(argv[1]);
  for (int m : {76, 80, 84, 88, 92, 96}) {
    if (argc >= 4 ? m != stoi(argv[3]) : m > 84)
      continue;
    if (fresh && m < 88)
      return 1;
    Test study(m, files, argv[2], fresh && m == 96 ? 2 : 0);
    study.fast = (argc >= 4);
    for (int f : {0, 1})
      study.prefix(f);
    for (int i = 0; i < 3; i++)
      study.query(i);
  }
}
