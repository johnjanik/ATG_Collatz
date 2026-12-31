// Second implementation of the partner-pair intersection. Loop over pairs
// of actual neighbors and use packed bit sets, including exact weight colors.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using U = uint64_t;
using namespace std;
struct Row {
  int v, a;
  bool triple;
};
struct Result {
  int hits = 0, ten = 0, best = 0, y = 0, z = 0, w = -1;
  vector<int> anchors;
};
struct Sets {
  vector<int> ids;
  vector<U> masks;
};
struct Study {
  int m, k, f;
  vector<Row> first, anchors;
  array<vector<unsigned char>, 3> code;
  vector<int> keep;
  void load(const string &data, const string &raw) {
    string line;
    ifstream in(data + "/ten_paths.csv");
    getline(in, line);
    while (getline(in, line)) {
      replace(line.begin(), line.end(), ',', ' ');
      istringstream input(line);
      int i, j, q0, q1, q2, b, v, a;
      string x, y, z;
      input >> i >> j >> v >> x >> y >> z >> a >> q0 >> q1 >> q2 >> b;
      if (i != m || j != f)
        continue;
      assert(q0 == 3 && q1 == 3);
      first.push_back({v, a, b == 7 && q2 == 3});
      if (first.back().triple)
        anchors.push_back(first.back());
    }
    assert(!anchors.empty());
    int L = 1 << (m / 4);
    for (int i = 0; i < 3; i++) {
      ifstream file(raw + "/" + to_string(m) + "_" + to_string(i) + ".codes",
                    ios::binary);
      code[i].resize(L);
      file.read(reinterpret_cast<char *>(code[i].data()), L);
      assert(file);
    }
  }
  void calculate(ostream &out, ostream &degrees, int mode) {
    vector<Row> pool;
    for (int j = 0; j < int(anchors.size()); j++)
      if (!mode || (keep[j] & mode))
        pool.push_back(anchors[j]);
    int n = pool.size(), h = (n + 63) / 64;
    vector<int> d1(n), d2(n), a1(n), a2(n), all1(n), all2(n);
    vector<U> high(h);
    for (int i = 0; i < n; i++)
      if (pool[i].a >= k)
        high[i / 64] |= U(1) << (i % 64);
    Sets left[3], right[3];
    for (auto r : first) {
      for (int j : {1, 2}) {
        if (j == 2 && !r.triple)
          continue;
        Sets *s = j == 1 ? left : right;
        bool used[3] = {};
        auto &deg = j == 1 ? d1 : d2;
        auto &success = j == 1 ? a1 : a2;
        for (int i = 0; i < n; i++) {
          int g = abs(r.v - pool[i].v);
          if (!g || code[j][g] != 7)
            continue;
          success[i]++;
          int c = int(code[j - 1][g]) - 4;
          if (c != 3)
            (j == 1 ? all1 : all2)[i]++;
          if (c < 0 || c >= 3)
            continue;
          deg[i]++;
          if (!used[c]) {
            used[c] = true;
            s[c].ids.push_back(r.v);
            s[c].masks.resize(s[c].masks.size() + h);
          }
          s[c].masks[s[c].masks.size() - h + i / 64] |= U(1) << (i % 64);
        }
      }
    }
    if (!mode) {
      for (int i = 0; i < n; i++) {
        bool half = a1[i] && a2[i] && 2 * d1[i] >= a1[i] && 2 * d2[i] >= a2[i];
        bool broad =
            a1[i] && a2[i] && 2 * all1[i] >= a1[i] && 2 * all2[i] >= a2[i];
        keep.push_back(half + 2 * broad);
        degrees << m << ',' << f << ',' << pool[i].v << ',' << pool[i].a << ','
                << d1[i] << ',' << a1[i] << ',' << d2[i] << ',' << a2[i] << ','
                << half << ',' << all1[i] << ',' << all2[i] << ',' << broad
                << '\n';
      }
    }
    for (int c = 0; c < 3; c++) {
      Result res[3];
      auto &l = left[c], &r = right[c];
      int freq[200] = {}, touched[200];
      for (int u = 0; u < int(l.ids.size()); u++)
        for (int v = 0; v < int(r.ids.size()); v++) {
          if (l.ids[u] == r.ids[v])
            continue;
          const U *p = l.masks.data() + u * h, *q = r.masks.data() + v * h;
          int ns[3] = {}, w = -1, cnt = 0;
          for (int i = 0; i < h; i++) {
            U bits = p[i] & q[i];
            ns[0] += __builtin_popcountll(bits);
            for (U b = bits & high[i]; b; b &= b - 1) {
              ns[1]++;
              int a = pool[64 * i + __builtin_ctzll(b)].a;
              if (!freq[a])
                touched[cnt++] = a;
              int z = ++freq[a];
              if (z > ns[2] || (z == ns[2] && a < w)) {
                ns[2] = z;
                w = a;
              }
            }
          }
          for (int i = 0; i < cnt; i++)
            freq[touched[i]] = 0;
          for (int i = 0; i < 3; i++) {
            auto &a = res[i];
            a.hits += ns[i] > 0;
            a.ten += ns[i] >= 10;
            if (ns[i] <= a.best)
              continue;
            a.best = ns[i];
            a.y = l.ids[u];
            a.z = r.ids[v];
            a.w = i == 2 ? w : -1;
            a.anchors.clear();
            for (int j = 0; j < n && a.anchors.size() < 10; j++)
              if ((p[j / 64] & q[j / 64] & (U(1) << (j % 64))) &&
                  (!i || (i == 1 ? pool[j].a >= k : pool[j].a == w)))
                a.anchors.push_back(pool[j].v);
          }
        }
      int i = 0;
      for (auto &a : res) {
        out << m << ',' << f << ',' << c + 1 << ','
            << array<string, 3>{"all", "high", "fixed"}[i++] << ',' << a.hits
            << ',' << a.ten << ',' << a.best << ',' << a.y << ',' << a.z << ','
            << a.w << ',';
        for (int j = 0; j < int(a.anchors.size()); j++)
          out << (j ? " " : "") << a.anchors[j];
        out << '\n';
      }
    }
  }
};
int main(int argc, char **argv) {
  if (argc != 4)
    return 1;
  string data = argv[1], raw = argv[2], path = argv[3];
  ofstream out(path + "/ten_joint.csv"), strict(path + "/ten_half.csv"),
      deg(path + "/ten_degrees.csv");
  ofstream broad(path + "/ten_broad.csv");
  broad << "m,prefix,color,mode,pairs,ten,maximum,y1,y2,weight,anchors\n";
  out << "m,prefix,color,mode,pairs,ten,maximum,y1,y2,weight,anchors\n";
  strict << "m,prefix,color,mode,pairs,ten,maximum,y1,y2,weight,anchors\n";
  deg << "m,prefix,v,a,new1,degree1,new2,degree2,half,allnew1,allnew2,broad\n";
  ifstream in(data + "/ten_populations.csv");
  string row;
  getline(in, row);
  while (getline(in, row)) {
    replace(row.begin(), row.end(), ',', ' ');
    istringstream line(row);
    Study s;
    int t, r;
    line >> s.m >> s.f >> t >> r >> s.k;
    s.load(data, raw);
    s.calculate(out, deg, 0);
    s.calculate(strict, deg, 1);
    s.calculate(broad, deg, 2);
    cerr << s.m << " " << s.f << " done\n";
  }
  return !(out && strict && deg && broad);
}
