// Exact ordered pair census on the registered high populations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

using Int = __uint128_t;
using Count = std::uint64_t;
using Word = std::uint32_t;

std::string decimal(Int v) {
  if (!v)
    return "0";
  std::string result;
  while (v) {
    result.push_back('0' + int(v % 10));
    v /= 10;
  }
  std::reverse(result.begin(), result.end());
  return result;
}

inline Int step(Int x) { return x & 1 ? (3 * x + 1) / 2 : x / 2; }
struct Row {
  std::array<Int, 57> state;
  Count active;
  Word word;
  int res;
};

struct Counts {
  Count total[8][8]{}, sep[8][8]{};
  int size = 0;
  void add(int i, int j, bool keep) {
    total[i][j] += 2;
    if (keep)
      sep[i][j] += 2;
  }
};

class Shell {
  const int m, h;
  const Word mask;
  Int short_radius, end_radius;
  int need[113], safe[113], cut, first;
  Int power[29];
  Count N = 0, B = 0, nU = 0, nV = 0;
  Int sum_n = 0, sum_Y = 0, sum_Z = 0;
  std::map<std::tuple<char, int, int>, std::vector<Row>> groups;

  void past(int i, Word low, Int x, int w) {
    if (i < m) {
      for (Word d : {0U, 1U}) {
        Int y = x + d * power[w];
        int v = w + int(y & 1);
        if (v >= need[i + 1])
          past(i + 1, low + (d << i), step(y), v);
      }
      return;
    }
    x += power[w];
    for (int j = m; j < 2 * m; ++j) {
      w += int(x & 1);
      if (w < need[j + 1] || 5 * w >= 7 * m)
        return;
      x = step(x);
    }
    ++N;
    Row row{};
    Count bits = 0;
    int a = 0;
    bool floor = true;
    for (int j = 0; j <= 2 * m; ++j) {
      row.state[j] = x;
      if (20 * a >= 11 * j)
        row.active |= Count(1) << j;
      if (w + a < safe[2 * m + j])
        floor = false;
      if (j == 2 * m)
        break;
      bits |= Count(x & 1) << j;
      a += int(x & 1);
      x = step(x);
    }
    if (a < cut)
      return;
    ++B;
    if (!floor)
      return;
    const bool u = __builtin_popcountll(bits & ((Count(1) << m) - 1)) >= first;
    const int offset = u ? 0 : m;
    if (u)
      ++nU;
    else
      ++nV;
    sum_n += low + (1U << m);
    sum_Y += row.state[0];
    sum_Z += row.state[2 * m];
    row.word = (bits >> offset) & ((1U << m) - 1);
    for (int j : {offset, offset + h, offset + m})
      row.res = 6 * row.res + int(row.state[j] % 6);
    int w1 = __builtin_popcount(row.word & mask);
    int w2 = __builtin_popcount(row.word >> h);
    assert(w1 + w2 >= first);
    groups[{u ? 'U' : 'V', w1, w2}].push_back(row);
  }

  void histogram(char side, int w1, int w2, const std::vector<Row> &g,
                 std::ostream &out) const {
    int n = int(g.size());
    // A sorted sweep at each query finds every excluded pair, including
    // mergers. Store only the smaller index at its larger partner. A stamp
    // array below ensures that one pair failing at multiple queries is
    // subtracted just once.
    std::vector<std::vector<int>> near(n);
    std::vector<int> order;
    for (int t = 0; t <= 2 * m; ++t) {
      order.clear();
      for (int i = 0; i < n; ++i)
        if ((g[i].active >> t) & 1)
          order.push_back(i);
      std::sort(order.begin(), order.end(),
                [&](int i, int j) { return g[i].state[t] < g[j].state[t]; });
      const Int rad = t == 2 * m ? end_radius : short_radius;
      int left = 0;
      for (int j = 0; j < int(order.size()); ++j) {
        int a = order[j];
        while (g[a].state[t] - g[order[left]].state[t] > rad)
          ++left;
        for (int k = left; k < j; ++k) {
          int b = order[k];
          near[std::max(a, b)].push_back(std::min(a, b));
        }
      }
    }
    Counts base;
    base.size = n;
    std::map<int, Counts> refine;
    std::vector<int> tag(n, -1);
    std::vector<Word> words;
    std::vector<int> residues;
    for (int i = 0; i < n; ++i) {
      const Row &r = g[i];
      Counts &q = refine[r.res];
      ++q.size;
      for (int j : near[i])
        tag[j] = i;
      for (int j = 0; j < i; ++j) {
        Word v = words[j] ^ r.word;
        int x = __builtin_popcount(v & mask) / 2;
        int y = __builtin_popcount(v >> h) / 2;
        bool keep = tag[j] != i;
        base.add(x, y, keep);
        if (r.res == residues[j])
          q.add(x, y, keep);
      }
      words.push_back(r.word);
      residues.push_back(r.res);
    }
    auto print = [&](const Counts &c, int res) {
      Count s = 0;
      for (int i = 0; i <= h / 2; ++i)
        for (int j = 0; j <= h / 2; ++j) {
          s += c.total[i][j];
          if (c.total[i][j] || (!i && !j))
            out << m << ',' << side << ',' << (res < 0 ? 'J' : 'Q') << ',' << w1
                << ',' << w2 << ',' << res << ',' << c.size << ',' << i << ','
                << j << ',' << c.total[i][j] << ',' << c.sep[i][j] << '\n';
        }
      assert(s == Count(c.size) * (c.size - 1));
    };
    print(base, -1);
    for (const auto &[res, c] : refine)
      print(c, res);
  }

public:
  explicit Shell(int size) : m(size), h(m / 2), mask((1U << h) - 1) {
    assert(m <= 28 && m % 2 == 0);
    // Python supplies exact integer thresholds in increasing m.
    int check, short_val, end_val;
    std::cin >> check >> short_val >> end_val >> cut >> first;
    assert(check == m);
    short_radius = short_val;
    end_radius = end_val;
    for (int j = 0; j <= 4 * m; ++j)
      std::cin >> need[j] >> safe[j];
    if (!std::cin)
      throw std::runtime_error("Missing threshold table");
    power[0] = 1;
    for (int j = 1; j <= m; ++j)
      power[j] = power[j - 1] * 3;
  }

  void run(std::ostream &shells, std::ostream &pairs) {
    past(0, 0, 0, 0);
    shells << m << ',' << N << ',' << B << ',' << nU + nV << ',' << nU << ','
           << nV << ',' << decimal(sum_n) << ',' << decimal(sum_Y) << ','
           << decimal(sum_Z) << ',' << decimal(short_radius) << ','
           << decimal(end_radius) << std::endl;
    for (const auto &[key, g] : groups) {
      auto [side, w1, w2] = key;
      histogram(side, w1, w2, g, pairs);
    }
    pairs.flush();
    std::cout << m << " eligible " << N << " high " << B << " U " << nU << " V "
              << nV << std::endl;
  }
};

int main(int argc, char **argv) {
  std::string dir = argc > 1 ? argv[1] : "data";
  std::ofstream shells(dir + "/johnson_shells.csv"),
      pairs(dir + "/johnson_pairs.csv");
  if (!shells || !pairs)
    return 2;
  shells
      << "m,N,B,H,U,V,sum_n_H,sum_Y_H,sum_Z_H,active_radius,terminal_radius\n";
  pairs << "m,side,group,w1,w2,residues,rows,j1,j2,pairs,separated\n";
  for (int m = 18; m <= 28; m += 2)
    Shell(m).run(shells, pairs);
  return !shells || !pairs;
}
