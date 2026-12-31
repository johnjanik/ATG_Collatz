// Independent reconstruction of the main finite test plus exploratory controls.
// Enumerate prefixes in increasing numerical order, lift every survivor,
// and advance phase numerators recursively instead of constructing rotations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using Wide = __uint128_t;
using U = uint64_t;
struct Record {
  U x, Y, Z, bits;
  int u;
  bool high;
};
struct Step {
  int state, bin;
  bool odd, on;
};
struct Group {
  int votes = 0, ones = 0;
};
struct Ratio {
  int a = 0, b = 1;
  bool operator<(const Ratio &z) const {
    return int64_t(a) * z.b < int64_t(b) * z.a;
  }
};
void run(int m, std::ofstream &out, std::ofstream &detail) {
  int n = 2 * m, t = 3 * m / 4;
  // Small-grid thresholds verified by the accompanying integer checker.
  int k = std::array<int, 7>{21, 23, 25, 27, 30, 32, 34}[(m - 18) / 2];
  std::vector<Record> rows;
  std::vector<Group> stats(61 * 61 * 61 * 5);
  Wide sx = 0, sy = 0, sz = 0;
  int H = 0;
  auto index = [&](int i, int u, int a, int c) {
    return (((u % 5) * 61 + i) * 61 + a) * 61 + c;
  };
  for (U r = 0; r < (U(1) << t); ++r) {
    Wide z = r, p = 1;
    int l = 0, i = 0;
    for (; i < t; ++i) {
      if (z % 2) {
        p *= 3;
        z = 3 * z + 1;
        ++l;
      }
      z /= 2;
      if (p < (Wide(2) << i))
        break;
    }
    if (i < t)
      continue;
    for (U v = U(1) << (m - t); v < U(2) << (m - t); v++) {
      U x = r + (v << t);
      Wide w = z + v * p, y = p;
      int u = l, j = t;
      for (; j < n; ++j) {
        if (w % 2) {
          y *= 3;
          w = 3 * w + 1;
          ++u;
        }
        w /= 2;
        if (y < (Wide(2) << j))
          break;
      }
      if (j != n || 5 * u >= 7 * m)
        continue;
      assert(w <= UINT64_MAX);
      int a = 0, c = 0;
      U Y = w, bits = 0;
      for (j = 0; j < n; j++) {
        auto &s = stats[index(j, u, a, c)];
        s.votes++;
        c += a * 20 >= j * 11;
        if (w % 2) {
          ++a;
          ++s.ones;
          bits |= U(1) << j;
          w = 3 * w + 1;
        }
        w /= 2;
      }
      assert(w <= UINT64_MAX);
      sx += x;
      sy += Y;
      sz += w;
      H += a >= k;
      rows.push_back({x, Y, U(w), bits, u, a >= k});
    }
  }
  int N = rows.size(), hi = 0, lo = 61;
  for (auto &r : rows) {
    lo = std::min(lo, r.u);
    hi = std::max(hi, r.u);
  }
  assert(hi - lo < 5);
  auto printWide = [](Wide a) {
    const char *digits = "0123456789abcdef";
    std::string s;
    do {
      s += digits[a % 16];
      a /= 16;
    } while (a);
    std::reverse(s.begin(), s.end());
    return s;
  };
  out << m << ',' << N << ',' << H << ',' << printWide(sx) << ','
      << printWide(sy) << ',' << printWide(sz);
  std::array<int, 11> totals{};
  Ratio largest;
  U witness = 0;
  int at = -1;
  for (int start = 0, end; start < N; start = end) {
    end = start + 1;
    while (end < N && (rows[end].x - rows[start].x) % (U(1) << t) == 0)
      ++end;
    int size = end - start;
    std::vector<Step> all(size * n);
    for (int h = 0; h < size; h++) {
      auto &r = rows[start + h];
      Wide p = 1;
      for (int i = 0; i < r.u; i++)
        p *= 3;
      Wide num = (Wide(r.Y) << (n - t)) - p * (r.x >> t);
      int a = 0, c = 0;
      for (int i = 0; i < n; i++) {
        bool odd = (r.bits >> i) & 1, on = 20 * a >= 11 * i;
        int b = (num >> (n + i - t - 2)) % 8;
        all[h * n + i] = {index(i, r.u, a, c), b, odd, on};
        if (odd)
          num = 3 * num + (Wide(1) << (n + i - t));
        a += odd;
        c += on;
      }
    }
    for (int h = 0; h < size; h++) {
      if (!rows[start + h].high)
        continue;
      std::array<int, 11> yes{};
      bool prev = false, prevOdd = false, prevBias = false;
      Ratio prevR;
      std::vector<int> older, last;
      for (int i = 0; i < n; i++) {
        auto &s = all[h * n + i];
        auto z = stats[s.state];
        bool active = s.on && z.votes >= 20, bias = 20 * z.ones > 11 * z.votes;
        Ratio rate{z.ones, z.votes};
        std::vector<int> cur;
        if (active) {
          for (int l = 0; l < size; l++) {
            auto d = all[l * n + i];
            if (h != l && s.state == d.state && s.bin == d.bin &&
                s.odd == d.odd)
              cur.push_back(l);
          }
          if (!cur.empty() && ((s.odd && bias) ||
                               (m == 30 && rows[start + h].x == 1506507375ULL &&
                                (i == 19 || i == 20)))) {
            auto &x = rows[start + h];
            for (int l : cur) {
              auto &y = rows[start + l];
              detail << m << ',' << x.x << ',' << i << ',' << x.Y << ',' << x.Z
                     << ',' << x.u << ',' << s.bin << ',' << z.ones << ','
                     << z.votes << ',' << y.x << ',' << y.Y << ',' << y.Z << ','
                     << y.high << '\n';
            }
          }
          if (s.odd && bias && !cur.empty()) {
            yes[0] = 1;
            if (!older.empty())
              yes[1] = 1;
            older = cur;
          }
        }
        if (prev && active) {
          bool both = s.odd && prevOdd;
          bool skew = bias && prevBias;
          bool neighbors = !cur.empty() && !last.empty();
          bool change = neighbors;
          for (int l : cur)
            if (std::find(last.begin(), last.end(), l) != last.end())
              change = false;
          yes[2] |= skew;
          yes[3] |= skew && both;
          yes[4] |= skew && neighbors;
          yes[5] |= skew && neighbors && both;
          yes[6] |= skew && change;
          yes[7] |= skew && change && both;
          yes[8] |= both && neighbors;
          yes[9] |= both && change;
          if (both && change) {
            auto q = std::min(prevR, rate);
            yes[10] |= 2 * q.a > q.b;
            if (largest < q) {
              largest = q;
              witness = rows[start + h].x;
              at = i - 1;
            }
          }
        }
        last.swap(cur);
        prev = active;
        prevOdd = s.odd;
        prevBias = bias;
        prevR = rate;
      }
      for (int v = 0; v < 11; v++)
        totals[v] += yes[v];
    }
  }
  for (int a : totals)
    out << ',' << a;
  out << ',' << largest.a << ',' << largest.b << ',' << witness << ',' << at
      << std::endl;
  std::cout << m << " done\n";
}
int main() {
  std::ofstream out("controls.csv");
  std::ofstream detail("examples.csv");
  detail << "m,x,i,Y,Z,u,bin,odds,votes,companion,other_Y,other_Z,other_high\n";
  out << "m,N,high,sum_start_hex,sum_Y_hex,sum_Z_hex,single,twice_any_spacing,"
         "skew_any,skew_odd,skew_neighbors_any,skew_neighbors_odd,skew_switch_"
         "any,skew_switch_odd,neighbors_odd,switch_odd,majority_switch_odd,max_"
         "num,max_den,x,i\n";
  for (int m = 18; m <= 30; m += 2)
    run(m, out, detail);
  return !out;
}
