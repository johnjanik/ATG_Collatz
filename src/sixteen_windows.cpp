// Exact local graph on genuine integer histories, in 24 disjoint windows.
// LP64, GMP. Keep assertions enabled. See the preregistration for the gates.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using U = uint64_t;
using W = __uint128_t;
using Z = mpz_class;
static_assert(sizeof(unsigned long) == 8);
#ifdef NDEBUG
#error "Enable assertions for exact phase and range checks"
#endif
constexpr int NW = 24;
constexpr W ONE = W(1) << 64;
Z power(int b, int e) {
  Z x;
  mpz_ui_pow_ui(x.get_mpz_t(), b, e);
  return x;
}

// Store floor(2^128 times the rotation) mod 2^128. The omitted tail in
// its product by g is in [0,g). Refuse a product if its top word could change.
W phase(int r, int D) {
  assert(D >= 91 && D <= 260);
  Z z = power(3, r);
  if (D <= 128)
    z <<= 128 - D;
  else
    z >>= D - 128;
  U lo = z.get_ui();
  z >>= 64;
  return (W(z.get_ui()) << 64) | lo;
}
U top(W p, int g) {
  W z = p * g;
  assert(U(z) <= UINT64_MAX - U(g));
  return U(z >> 64);
}
// Half-band of x/y, open on the left. The common factor 2^64 is omitted.
int band(W x, W y) {
  assert(x && y);
  int e = 0;
  while (x <= y) {
    x *= 2;
    --e;
  }
  while (x > 2 * y) {
    y *= 2;
    ++e;
  }
  return 2 * e + int(2 * x > 3 * y);
}
int certify(W x, W y, W divisor) {
  assert(x > 0 && x <= y);
  int b = band(y, divisor);
  assert(b == band(x, divisor) && b >= 0 && b < 160);
  return b;
}
struct Setting {
  int m, n, t, L, r, k = 0, cut = 1, amax = 1, small = 1, block;
  int endmin = 0;
  vector<int> gate, floor_gate;
  vector<int> basekey;
  Setting(int m)
      : m(m), n(2 * m), t(3 * m / 4), L(1 << (m - t)), r(t - 2 + (n - t) / 2),
        block(1 << ((4 * m + 99) / 100)) {
    assert(m == 72 || m == 76 || m == 80);
    while (power(3, 5 * k + 7 * m) < power(2, 20 * m))
      ++k;
    assert(5 * r < 7 * m);
    while (power(cut, 1000) < power(2, 73 * m))
      ++cut;
    while (power(amax + 1, 50) <= power(2, 9 * m))
      ++amax;
    while (power(small + 1, 1000) <= power(2, 71 * m))
      ++small;
    // Rigorous enclosing interval for log2(3).
    assert(power(2, 1584962) < power(3, 1000000) &&
           power(3, 1000000) < power(2, 1584963));
    endmin = (3781051 * m + 1584962 - 1) / 1584962;
    assert(1584963 * (endmin - 1) < 3781051 * m &&
           1584962 * endmin >= 3781051 * m);
    int a = 0, b = 0;
    for (int j = 0; j <= 2 * n; ++j) {
      if (power(3, a) < power(2, j))
        ++a;
      if (power(3, 50 * b) * power(2, 37 * m) < power(2, 50 * j))
        ++b;
      gate.push_back(a);
      floor_gate.push_back(b);
    }
    basekey.resize(L);
    for (int g = 1; g < L; ++g) {
      int u = g;
      while (!(u & 1))
        u /= 2;
      while (u % 3 == 0)
        u /= 3;
      if (g / u <= amax)
        basekey[g] = ((g / u * 36 + u % 36) * 64 + band(L - g, 1));
    }
  }
  int start(int j) const { return n * j / NW; }
};
// Keys for matching include size, valuations, unit, signed side,
// remaining width and opportunity. Current sign is sorted last.
struct Candidate {
  U key, p;
  int g;
  bool operator<(const Candidate &o) const {
    return key == o.key ? p < o.p : key < o.key;
  }
};
struct Block {
  int pos[16], neg[16];
};
struct Layout {
  vector<Candidate> list;
  vector<Block> blocks;
  vector<int> idx;
  explicit Layout(int L) : idx(L, -1) { list.reserve(L / 2 + 1000); }
  void make(const Setting &s, int i, int a, int bit) {
    int h = bit < 0 ? 0 : 1, C = !h ? 1 : (bit ? 3 : 2), d = 8 * C;
    W omega = phase(s.r + a, s.n + i + h + 1 - s.t);
    list.clear();
    blocks.clear();
    fill(idx.begin(), idx.end(), -1);
    for (int g = 1; g < s.L; ++g) {
      if (!s.basekey[g])
        continue;
      U p = top(omega, g);
      U frac = p & ((U(1) << 63) - 1);
      int left = frac >> 62, neg = ((p >> 63) ^ left);
      // No tie at any multiple of 2^-64 since v2(g) < D-64.
      U dist = left ? (U(1) << 63) - 1 - frac : frac;
      if (W(dist) * d >= ONE)
        continue;
      W high = ONE - W(dist) * d;
      assert(high > U(d));
      W low = high - d;
      int bx = certify(low, high, d);
      auto F = [&](W x) -> W {
        if (!h)
          return 8 * x;
        if (!bit)
          return 2 * x;
        return 2 * (x + (x > ONE / 2 ? x - ONE / 2 : 0));
      };
      int bf = certify(F(low), F(high), d);
      U key = (((U(s.basekey[g]) * 2 + left) * 160 + bx) * 160 + bf) * 2 + neg;
      list.push_back({key, p, g});
    }
    sort(list.begin(), list.end());
    for (size_t j = 1; j < list.size(); ++j)
      assert(list[j - 1].key != list[j].key || list[j - 1].p != list[j].p);
    for (size_t lo = 0, hi; lo < list.size(); lo = hi) {
      size_t mid = lo;
      while (mid < list.size() && list[mid].key == (list[lo].key & ~U(1)))
        mid++;
      hi = mid;
      while (hi < list.size() && list[hi].key == (list[lo].key | 1))
        hi++;
      size_t cnt = min(mid - lo, hi - mid) / s.block;
      for (size_t l = 0; l < cnt; ++l) {
        Block b{};
        for (int k = 0; k < s.block; ++k) {
          b.pos[k] = list[lo + l * s.block + k].g;
          b.neg[k] = list[mid + l * s.block + k].g;
          idx[b.pos[k]] = int(blocks.size());
        }
        blocks.push_back(b);
      }
    }
  }
};
struct Obs {
  int a, b, q, c, p;
}; // entrance weight, then (bit,bin) twice
struct Row {
  int f, v, an;
  bool height;
  Z y, z;
  array<Obs, NW> obs;
  unsigned activity = 0, majority = 0, both = 0;
  array<unsigned, 8> hits{};
};
vector<Row> population(const Setting &s, ostream &out) {
  vector<Row> rows;
  map<pair<int, int>, W> phases;
  for (int f : {0, 1}) {
    Z xw = 0, y = 0, p = 1;
    int a = 0;
    for (int j = 0; j < s.t; ++j) {
      bool odd = (j != s.t - 6 - 2 * f && j != s.t - 5 - 2 * f);
      if ((y.get_ui() & 1) != odd) {
        y += p;
        xw += power(2, j);
      }
      if (odd) {
        ++a;
        p *= 3;
        y = 3 * y + 1;
      }
      y >>= 1;
      assert(a >= s.gate[j + 1]);
    }
    Z sy = 0, sz = 0;
    int count = 0, high = 0;
    for (int v = s.L; v < 2 * s.L; ++v) {
      Z x = y + p * v;
      int r = a;
      bool ok = true;
      for (int j = s.t; j < s.n; ++j) {
        if (mpz_odd_p(x.get_mpz_t())) {
          x = 3 * x + 1;
          ++r;
        }
        x >>= 1;
        if (r < s.gate[j + 1] || r > s.r) {
          ok = false;
          break;
        }
      }
      if (!ok || r != s.r)
        continue;
      Row row{};
      row.f = f;
      row.v = v;
      row.y = x;
      row.height = true;
      sy += x;
      int j = 0;
      for (int i = 0; i < s.n; ++i) {
        int b = x.get_ui() & 1;
        if (j < NW && i >= s.start(j)) {
          auto it = phases.try_emplace({i, r}, 0);
          if (it.second)
            it.first->second = phase(r, s.n + i + 1 - s.t);
          int q = int((~top(it.first->second, v)) >> 61) ^ (4 * b);
          Obs &o = row.obs[j];
          if (i == s.start(j)) {
            o.a = r - s.r;
            o.b = b;
            o.q = q;
          } else {
            assert(i == s.start(j) + 1);
            o.c = b;
            o.p = q;
            if (20 * o.a >= 11 * (i - 1) && 20 * (o.a + o.b) >= 11 * i)
              row.activity |= 1u << j;
            ++j;
          }
        }
        if (b) {
          x = 3 * x + 1;
          ++r;
        }
        x >>= 1;
        row.height &= r >= s.floor_gate[s.n + i + 1];
      }
      assert(j == NW);
      row.height &= r >= s.endmin;
      row.z = x;
      row.an = r - s.r;
      high += row.an >= s.k;
      ++count;
      sz += x;
      rows.push_back(move(row));
    }
    out << s.m << ',' << f << ',' << s.t << ',' << s.L << ',' << s.r << ','
        << s.k << ',' << s.cut << ',' << s.endmin << ',' << xw << ',' << count
        << ',' << high << ',' << sy << ',' << sz << '\n';
  }
  return rows;
}

using Cells = array<vector<int>, 16>;
using Codes = vector<unsigned char>;
// Compute weights once per state, using all current cells. Visit just blocks
// touched on their positive side. Geometry always includes zero-weight gaps.
struct Graph {
  const Setting &s;
  vector<Row> &rows;
  vector<U> w;
  vector<int> touched;
  vector<int> deg;
  vector<array<int, 4>> degree;
  U mass;
  Graph(const Setting &s, vector<Row> &rows)
      : s(s), rows(rows), w(s.L), deg(rows.size()), degree(rows.size()) {}
  int gap(int x, int y) const { return abs(rows[x].v - rows[y].v); }
  template <class Callback> void pairs(const vector<int> &cell, Callback fn) {
    for (size_t a = 0; a < cell.size(); ++a)
      for (size_t b = 0; b < a; ++b)
        fn(cell[a], cell[b], gap(cell[a], cell[b]));
  }
  // Code - 4 names a failure. 7 is success. Unmatched and unsupported
  // gaps can never be witnesses and are stored as zero.
  void mark(const Cells &cells, const Layout &layout, Codes &code,
            vector<char> &alive) {
    touched.clear();
    mass = 0;
    for (auto &cell : cells) {
      int d = int(cell.size());
      int denom = 1;
      while (denom < d)
        denom *= 2;
      U scale = s.L / denom;
      mass += scale * d * (d - 1);
      for (int x : cell) {
        deg[x] = 0;
        alive[x] = d >= s.cut;
        degree[x] = {};
      }
      pairs(cell, [&](int, int, int g) {
        if (!w[g])
          touched.push_back(g);
        w[g] += 2 * scale;
      });
    }
    vector<char> done(layout.blocks.size());
    for (int g : touched) {
      int h = layout.idx[g];
      if (h < 0 || done[h])
        continue;
      done[h] = true;
      const Block &b = layout.blocks[h];
      U pos = 0, neg = 0;
      for (int k = 0; k < s.block; ++k) {
        if (b.pos[k] > s.small)
          pos += w[b.pos[k]];
        neg += w[b.neg[k]];
      }
      for (int k = 0; k < s.block; ++k) {
        int u = b.pos[k];
        U val = w[u];
        if (u <= s.small || !val)
          continue;
        code[u] = 999 * pos <= 1001 * neg
                      ? 4
                      : (W(1000) * val * s.L < mass
                             ? 5
                             : (1000 * neg >= 997 * s.block * val ? 6 : 7));
      }
    }
    for (int g : touched)
      w[g] = 0;
    for (auto &cell : cells) {
      int d = int(cell.size());
      if (d < s.cut)
        continue;
      int minDegree = (d + 9999) / 10000;
      while (true) {
        for (int x : cell)
          deg[x] = 0;
        pairs(cell, [&](int x, int y, int g) {
          if (code[g] == 7 && alive[x] && alive[y]) {
            ++deg[x];
            ++deg[y];
          }
        });
        int erased = 0;
        for (int x : cell)
          if (alive[x] && deg[x] < minDegree) {
            alive[x] = 0;
            ++erased;
          }
        if (!erased || minDegree == 1)
          break;
      }
    }
  }
  void reset(Codes &code) {
    for (int g : touched)
      code[g] = 0;
  }
};
int maxsize(const Cells &g) {
  int d = 0;
  for (auto &cell : g)
    d = max(d, int(cell.size()));
  return d;
}
struct Run {
  Setting s;
  vector<Row> rows;
  Graph graph;
  Layout layout;
  Codes early, late;
  vector<char> alive, live;
  ostream &states;
  Run(int m, ostream &pop, ostream &st)
      : s(m), rows(population(s, pop)), graph(s, rows), layout(s.L), early(s.L),
        late(s.L), alive(rows.size()), live(rows.size()), states(st) {}
  void window(int j) {
    int i = s.start(j);
    map<int, vector<int>> group;
    for (int x = 0; x < int(rows.size()); ++x)
      group[rows[x].obs[j].a].push_back(x);
    unsigned mask = 1u << j;
    int visited = 0;
    for (auto &[a, ids] : group) {
      Cells first;
      int odd = 0, upper[2][2][8][8] = {}, maxd = 0;
      for (int x : ids) {
        auto o = rows[x].obs[j];
        int f = rows[x].f;
        first[8 * f + o.q].push_back(x);
        odd += o.b;
        maxd = max(maxd, ++upper[f][o.b][o.q][o.p]);
      }
      // The second cell must already have this many potential voters.
      if (maxd < s.cut)
        continue;
      layout.make(s, i, a, -1);
      ++visited;
      graph.mark(first, layout, early, alive);
      U mass0 = graph.mass;
      int n0 = layout.blocks.size();
      // Preserve first-query codes while building second states.
      vector<int> used = graph.touched;
      for (int b : {0, 1}) {
        array<Cells, 8> second;
        for (int x : ids)
          if (alive[x]) {
            auto o = rows[x].obs[j];
            if (o.b == b)
              second[o.q][8 * rows[x].f + o.p].push_back(x);
          }
        bool ready = false;
        for (int q = 0; q < 8; ++q) {
          const auto &cells = second[q];
          if (maxsize(cells) < s.cut)
            continue;
          if (!ready) {
            layout.make(s, i, a, b);
            ready = true;
          }
          int z = 0, o2 = 0;
          for (auto &cell : cells)
            for (int x : cell) {
              ++z;
              o2 += rows[x].obs[j].c;
            }
          bool maj = 20 * odd > 11 * int(ids.size()) && 20 * o2 > 11 * z;
          graph.mark(cells, layout, late, live);
          int marked = 0;
          array<U, 5> counts{};
          for (auto &cell : cells) {
            int d = cell.size();
            if (d < s.cut)
              continue;
            graph.pairs(cell, [&](int x, int y, int g) {
              if (!live[x] || !live[y] || late[g] != 7)
                return;
              assert(rows[x].obs[j].c == rows[y].obs[j].c);
              int c = early[g] == 7 ? 0 : (early[g] ? early[g] - 3 : 4);
              counts[c] += 2;
              if (c == 4)
                return;
              ++graph.degree[x][c];
              ++graph.degree[y][c];
            });
            for (int x : cell)
              if (live[x]) {
                ++marked;
                Row &r = rows[x];
                r.both |= mask;
                if (maj)
                  r.majority |= mask;
                for (int c = 0; c < 4; ++c) {
                  int k = graph.degree[x][c];
                  if (k * 100000 >= d)
                    r.hits[c] |= mask;
                  if (k * 100 >= d)
                    r.hits[c + 4] |= mask;
                }
              }
          }
          states << s.m << ',' << j << ',' << i << ',' << a << ',' << b << ','
                 << q << ',' << ids.size() << ',' << odd << ',' << mass0 << ','
                 << n0 << ',' << z << ',' << o2 << ',' << graph.mass << ','
                 << layout.blocks.size() << ',' << marked;
          for (U x : counts)
            states << ',' << x;
          states << '\n';
          graph.reset(late);
        }
      }
      for (int g : used)
        early[g] = 0;
    }
    cerr << "m=" << s.m << "  window " << j << "  first states evaluated "
         << visited << endl;
  }
  void write(ostream &out) {
    for (auto &r : rows) {
      out << s.m << ',' << r.f << ',' << r.v << ',' << r.an << ',' << r.height
          << ',' << r.activity << ',' << r.both << ',' << r.majority;
      for (unsigned h : r.hits)
        out << ',' << h;
      out << '\n';
    }
  }
};
int main(int argc, char **argv) {
  if (argc != 3)
    return 1;
  int m = stoi(argv[1]);
  string d = argv[2];
  ofstream pop(d + "/population.csv"), st(d + "/states.csv"),
      out(d + "/profiles.csv");
  pop << "m,prefix,t,L,r,k,cut,endmin,xw,rows,high,sumY,sumZ\n";
  st << "m,j,i,a,b,q,z0,odd0,mass0,groups0,z1,odd1,mass1,groups1,marked,edges0,"
        "edges1,edges2,edges3,other\n";
  out << "m,prefix,v,a,height,active,both,majority,h0,h1,h2,h3,t0,t1,t2,t3\n";
  if (!pop || !st || !out)
    return 1;
  Run calc(m, pop, st);
  for (int j = 0; j < NW; ++j)
    calc.window(j);
  calc.write(out);
  pop.flush();
  st.flush();
  out.flush();
  return !pop || !st || !out;
}
