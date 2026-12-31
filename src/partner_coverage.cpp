// Partner-list incidence counts in a three-query slice.  The input contains
// all possible first partners, with their exact starting and terminal values.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
using U = uint64_t;
using Z = mpz_class;
Z powz(unsigned b, unsigned e) {
  Z a;
  mpz_ui_pow_ui(a.get_mpz_t(), b, e);
  return a;
}

// Exact least allowed integral distance. 0.53105 = 10621/20000.
Z separation(int m) {
  Z r, a = powz(2, 10621 * m);
  int exact = mpz_root(r.get_mpz_t(), a.get_mpz_t(), 20000);
  return r + !exact;
}
struct Anchor {
  int v;
  Z z;
  bool live;
};
struct Degree {
  U first = 0, second = 0, repeated = 0;
  U seen = 0, two = 0, five = 0, ten = 0, raw = 0;
};
struct Partner {
  int v;
  bool last;
};
struct Masks {
  vector<int> id;
  vector<U> bits;
  int h;
  explicit Masks(int n) : h((n + 63) / 64) {}
  void put(int v, int i) {
    if (id.empty() || v != id.back()) {
      id.push_back(v);
      bits.resize(bits.size() + h);
    }
    bits[bits.size() - h + i / 64] |= U(1) << (i % 64);
  }
};
struct Census {
  int m, f, k;
  Z sep;
  vector<Partner> partners;
  map<int, vector<Anchor>> groups;
  array<vector<unsigned char>, 3> codes;
  vector<int> limit;
  Census(int M, int F, int K, const string &data, const string &raw)
      : m(M), f(F), k(K), sep(separation(M)) {
    int w = 0;
    for (int j = 0; j <= 4 * m; j++) {
      while (powz(3, 50 * w) * powz(2, 37 * m) < powz(2, 50 * j))
        w++;
      limit.push_back(w);
    }
    ifstream file(data + "/ten_paths.csv");
    string s;
    getline(file, s);
    while (getline(file, s)) {
      replace(s.begin(), s.end(), ',', ' ');
      istringstream line(s);
      int mm, ff, v, a, q0, q1, q2, bits;
      Z x, y, z;
      line >> mm >> ff >> v >> x >> y >> z >> a >> q0 >> q1 >> q2 >> bits;
      assert(line && mm == m && q0 == 3 && q1 == 3 && bits % 4 == 3);
      if (ff != f)
        continue;
      bool last = q2 == 3 && bits == 7;
      partners.push_back({v, last});
      if (!last)
        continue;
      int total = 0, mid = 0;
      bool live = true;
      for (int j = 1; j <= 4 * m; j++) {
        if (mpz_odd_p(x.get_mpz_t())) {
          x *= 3;
          x += 1;
          ++total;
        }
        x >>= 1;
        if (j == 2 * m) {
          assert(x == y);
          mid = total;
        }
        live &= total >= limit[j];
      }
      assert(x == z && total - mid == a);
      groups[a].push_back({v, z, live});
    }
    assert(!groups.empty());
    for (int j = 0; j < 3; ++j) {
      ifstream in(raw + "/" + to_string(m) + "_" + to_string(j) + ".codes",
                  ios::binary);
      auto &a = codes[j];
      a.resize(1 << (m / 4));
      in.read(reinterpret_cast<char *>(a.data()), a.size());
      assert(in && a[0] == 0);
    }
  }

  // The common anchors for a list are in increasing terminal order. For
  // each one, independently maximize the number selectable to its left
  // and right. Greedy packing from the outside gives both maxima.
  static void count(const Masks &left, const Masks &right, vector<Degree> &d,
                    const vector<int> &prev, const vector<int> &next) {
    const int h = left.h;
    vector<int> ids(d.size()), a(d.size()), b(d.size());
    for (int i = 0; i < int(left.id.size()); i++) {
      const U *l = &left.bits[i * h];
      for (int j = 0; j < int(right.id.size()); j++) {
        if (left.id[i] == right.id[j])
          continue;
        const U *r = &right.bits[j * h];
        int n = 0;
        for (int k = 0; k < h; k++) {
          for (U t = l[k] & r[k]; t; t &= t - 1)
            ids[n++] = 64 * k + __builtin_ctzll(t);
        }
        if (!n)
          continue;
        if (n == 1) {
          d[ids[0]].seen++;
          continue;
        }
        // a[k] is the maximum size of a packing ending at ids[k].
        // The prefix optimum is nondecreasing. Use its value at the last
        // admissible predecessor, and do the reverse for b.
        int p = -1;
        for (int k = 0; k < n; k++) {
          while (p + 1 < k && ids[p + 1] <= prev[ids[k]])
            ++p;
          a[k] = 1 + (p < 0 ? 0 : a[p]);
        }
        p = n;
        for (int k = n - 1; k >= 0; k--) {
          while (p - 1 > k && ids[p - 1] >= next[ids[k]])
            --p;
          b[k] = 1 + (p == n ? 0 : b[p]);
          int cap = a[k] + b[k] - 1;
          Degree &u = d[ids[k]];
          ++u.seen;
          u.two += cap >= 2;
          u.five += cap >= 5;
          u.ten += cap >= 10;
          u.raw += n >= 10;
        }
      }
    }
  }
  void run(ostream &out) {
    for (auto &[a, rows] : groups) {
      sort(rows.begin(), rows.end(), [](const Anchor &x, const Anchor &y) {
        return x.z != y.z ? x.z < y.z : x.v < y.v;
      });
      int n = rows.size();
      vector<int> prev(n, -1), next(n, n);
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
          if (rows[j].z - rows[i].z >= sep) {
            prev[j] = i;
            next[i] = min(next[i], j);
          }
        }
      // Columns 4..6 omit query-zero block membership on the second
      // change, solely for the separate replication and sensitivity test.
      vector<vector<Degree>> d(7, vector<Degree>(n));
      vector<Masks> left(4, Masks(n)), right(7, Masks(n));
      for (const auto &y : partners) {
        for (int i = 0; i < n; ++i) {
          int g = abs(y.v - rows[i].v);
          int c0 = codes[0][g], c1 = codes[1][g];
          int u = c1 == 7 && c0 >= 4 ? (c0 == 7 ? 0 : c0 - 3) : -1;
          int v = y.last && codes[2][g] == 7 && c1 >= 4 ? (c1 == 7 ? 0 : c1 - 3)
                                                        : -1;
          if (u >= 0) {
            ++d[u][i].first;
            if (rows[i].live)
              left[u].put(y.v, i);
          }
          if (v < 0)
            continue;
          if (v) {
            ++d[v + 3][i].second;
            if (rows[i].live)
              right[v + 3].put(y.v, i);
            if (c0 < 3)
              continue;
          }
          ++d[v][i].second;
          d[v][i].repeated += u == v;
          if (rows[i].live)
            right[v].put(y.v, i);
        }
      }
      for (int t = 0; t < 7; t++) {
        int c = t <= 3 ? t : t - 3;
        if (t > 3)
          for (int i = 0; i < n; i++)
            d[t][i].first = d[c][i].first;
        if (t > 3 && right[t].id == right[c].id &&
            right[t].bits == right[c].bits) {
          for (int i = 0; i < n; i++)
            if (rows[i].live)
              d[t][i] = d[c][i];
        } else
          count(left[c], right[t], d[t], prev, next);
        for (int i = 0; i < n; i++) {
          const Degree &q = d[t][i];
          U lists = q.first * q.second;
          assert(q.seen == (rows[i].live ? lists - q.repeated : 0));
          assert(q.two <= q.seen && q.five <= q.two && q.ten <= q.five &&
                 q.ten <= q.raw);
          assert(!c || !q.repeated);
          out << m << ',' << f << ',' << rows[i].v << ',' << a << ','
              << (a >= k) << ',' << rows[i].live << ',' << c << ',' << (t <= 3)
              << ',' << q.first << ',' << q.second << ',' << q.repeated << ','
              << lists << ',' << q.two << ',' << q.five << ',' << q.ten << ','
              << q.raw << '\n';
        }
      }
    }
    cerr << m << " prefix " << f << " finished, terminal distance " << sep
         << endl;
  }
};
int main(int argc, char **argv) {
  if (argc != 4)
    return 1;
  string data = argv[1], raw = argv[2], dest = argv[3];
  ifstream in(data + "/ten_populations.csv");
  ofstream out(dest + "/coverage.csv");
  out << "m,prefix,v,a,high,live,type,matched,first,second,repeat,lists,two,"
         "five,ten,raw\n";
  string line;
  getline(in, line);
  for (int i = 0; i < 2; i++) {
    getline(in, line);
    replace(line.begin(), line.end(), ',', ' ');
    istringstream s(line);
    int m, f, t, r, k;
    s >> m >> f >> t >> r >> k;
    assert(s && i == f);
    Census(m, f, k, data, raw).run(out);
  }
  out.flush();
  return !out;
}
