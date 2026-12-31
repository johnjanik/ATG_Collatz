// Exact shortcut Collatz scan by parity prefix. See the preregistration.
// Bounds for m <= 36: T^j(x)+1 <= (3/2)^j (x+1). At j <= 144 this is
// < 2^122. Even the product before division fits in an unsigned 128-bit word.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error "Keep assertions on"
#endif
using namespace std;
using U = uint64_t;
using B = __uint128_t;
ostream &put(ostream &out, B x) {
  if (x >= 10)
    put(out, x / 10);
  return out << int(x % 10);
}
struct Row {
  int v, bits;
  array<int, 5> weights{};
  bool high, band, dense;
};
struct Cell {
  U pairs = 0, hits = 0;
  B numerator = 0;
  void count(bool hit, U a) {
    ++pairs;
    hits += hit;
    numerator += a;
  }
};
struct Scan {
  int m, t, n, L, cut, endmin, minV;
  array<U, 37> p3{};
  array<int, 145> need{}, floor_need{};
  array<int, 513> count_cut{}, max_holes{}, gap_cut{}, unit{};
  vector<int> steps;
  array<int, 513> next{}, head{};
  vector<Row> rows;
  U prefixes = 0, eligible = 0, high = 0, sparse = 0, sparse_high = 0, band = 0,
    both = 0;
  B sumY = 0, sumZ = 0;
  Cell groups[2][3]{};
  explicit Scan(int m) : m(m), t(3 * m / 4), n(2 * m), L(1 << (m - t)) {
    assert(12 <= m && m <= 36 && m % 4 == 0 && L <= 512);
    cin >> cut >> endmin >> minV;
    for (int i = 1; i <= n; i++)
      cin >> need[i];
    for (int i = 1; i <= 2 * n; i++)
      cin >> floor_need[i];
    for (int i = 1; i <= L; i++) {
      cin >> count_cut[i] >> gap_cut[i];
      int u = i;
      while (u % 2 == 0)
        u /= 2;
      while (u % 3 == 0)
        u /= 3;
      unit[i] = u;
      if (u == 1 && (minV - 1) * i < L)
        steps.push_back(i);
      max_holes[i] = i - count_cut[i];
      assert(max_holes[i] >= max_holes[i - 1]);
    }
    assert(cin && minV >= 2 && minV <= L && count_cut[minV] == minV);
    p3[0] = 1;
    for (int j = 1; j <= t; j++)
      p3[j] = 3 * p3[j - 1];
    rows.reserve(L);
  }
  // For each step, link eligible indices of a residue in increasing order.
  // Endpoints may be trimmed until occupied. A span shorter than minV can
  // never hold count_cut[minV] votes. Holes never decrease on extension.
  void classify() {
    const int size = rows.size();
    if (size < minV)
      return;
    int maxlen = size;
    while (maxlen < L && count_cut[maxlen + 1] <= size)
      ++maxlen;
    for (int s : steps) {
      int cap = min(maxlen, (L - 1) / s + 1);
      int holes = max_holes[cap];
      fill_n(head.begin(), s, -1);
      for (int i = size - 1; i >= 0; i--) {
        int r = rows[i].v % s;
        next[i] = head[r];
        head[r] = i;
      }
      for (int r = 0; r < s; r++) {
        int cover = -1;
        for (int i = head[r]; i != -1; i = next[i]) {
          // If a previous qualifying span still has room, also try all
          // extensions of this left endpoint. A larger right end may qualify.
          int k = 1;
          for (int j = next[i]; j != -1; j = next[j]) {
            ++k;
            int len = (rows[j].v - rows[i].v) / s + 1;
            if (len > cap || len - k > holes)
              break;
            if (len >= minV && k >= count_cut[len])
              cover = max(cover, j);
          }
          rows[i].dense |= i <= cover;
        }
      }
    }
  }
  void pairs() {
    int size = rows.size();
    for (auto &x : rows) {
      sparse += !x.dense;
      sparse_high += !x.dense && x.high;
      band += !x.dense && x.band;
      both += !x.dense && x.band && x.high;
    }
    rows.erase(remove_if(rows.begin(), rows.end(),
                         [](const Row &x) { return x.dense || !x.band; }),
               rows.end());
    sort(rows.begin(), rows.end(),
         [](const Row &x, const Row &y) { return x.weights < y.weights; });
    for (int i = 0, j; i < int(rows.size()); i = j) {
      for (j = i + 1;
           j < int(rows.size()) && rows[i].weights == rows[j].weights; j++) {
      }
      if (j == i + 1)
        continue;
      U a = 1;
      for (int k = 0; k < 4; k++) {
        int z = rows[i].weights[k + 1] - rows[i].weights[k], b = n / 4 - z;
        a *= z * z + b * b;
      }
      int h = rows[i].high;
      for (int k = i; k < j; k++)
        for (int l = i; l < k; l++) {
          int g = abs(rows[k].v - rows[l].v);
          bool hit = rows[k].bits == rows[l].bits;
          groups[h][0].count(hit, a);
          if (g > gap_cut[size])
            groups[h][1].count(hit, a);
          if (unit[g] > gap_cut[size])
            groups[h][2].count(hit, a);
        }
    }
  }
  void prefix(int j, int w, U Y) {
    if (j < t) {
      for (int parity = 0; parity < 2; parity++) {
        if (w + parity < need[j + 1])
          continue;
        U z = Y + ((Y & 1) ^ parity) * p3[w];
        prefix(j + 1, w + parity, parity ? (3 * z + 1) / 2 : z / 2);
      }
      return;
    }
    ++prefixes;
    rows.clear();
    for (int v = L; v < 2 * L; v++) {
      B z = Y + p3[w] * v;
      int r = w;
      bool live = true;
      for (int i = t + 1; i <= n; i++) {
        int bit = z & 1;
        r += bit;
        if (r < need[i] || 5 * r >= 7 * m) {
          live = false;
          break;
        }
        z = bit ? (3 * z + 1) / 2 : z / 2;
      }
      if (!live)
        continue;
      ++eligible;
      sumY += z;
      Row row{};
      row.v = v;
      row.band = true;
      int W = r;
      for (int k = 0; k < 4; k++) {
        row.weights[k] = W;
        row.bits = 2 * row.bits + int(z & 1);
        for (int i = 1; i <= n / 4; i++) {
          int bit = z & 1;
          W += bit;
          row.band &= W >= floor_need[n + k * (n / 4) + i];
          z = bit ? (3 * z + 1) / 2 : z / 2;
        }
      }
      row.weights[4] = W;
      row.band &= W >= endmin;
      row.high = W - r >= cut;
      high += row.high;
      sumZ += z;
      rows.push_back(row);
    }
    if (rows.empty())
      return;
    classify();
    pairs();
  }
  void run() {
    prefix(0, 0, 0);
    cout << m << " " << prefixes << " " << eligible << " " << high << " "
         << sparse << " " << sparse_high << " " << band << " " << both << " ";
    put(cout, sumY) << " ";
    put(cout, sumZ) << endl;
    for (int i = 0; i < 2; i++)
      for (int j = 0; j < 3; j++) {
        Cell &a = groups[i][j];
        cout << i << " " << j << " " << a.pairs << " " << a.hits << " ";
        put(cout, a.numerator) << endl;
      }
  }
};
int main() {
  int m;
  if (!(cin >> m))
    return 1;
  Scan scan(m);
  scan.run();
}
