// Independent audit of the m=96 witness. Direct single steps, no jump table,
// no autocorrelation. For each requested gap look up a partner at v+g.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using Z = mpz_class;
using U = uint64_t;
using W = __uint128_t;
constexpr int m = 96, n = 192, t = 72, L = 1 << 24;
Z pow3(int k) {
  Z z;
  mpz_ui_pow_ui(z.get_mpz_t(), 3, k);
  return z;
}
Z two(int k) { return Z(1) << k; }
bool advance(Z &x) {
  bool odd = mpz_odd_p(x.get_mpz_t());
  if (odd) {
    x *= 3;
    x += 1;
  }
  x >>= 1;
  return odd;
}
struct Cell {
  vector<int> members;
  vector<unsigned char> bins;
  U scale[8] = {};
  unsigned size[8] = {}, odd[8] = {};
  Cell() : bins(L, 8) {}
  void add(int i, int bin, int bit) {
    members.push_back(i);
    bins[i] = bin;
    ++size[bin];
    odd[bin] += bit;
  }
  void finish() {
    for (int b = 0; b < 8; b++) {
      U scale0 = 1;
      while (scale0 < size[b])
        scale0 *= 2;
      scale[b] = L / scale0;
    }
  }
  U gap(int g) const {
    U count = 0;
    for (int i : members) {
      if (i + g >= L)
        break;
      unsigned b = bins[i];
      if (bins[i + g] == b)
        count += 2 * scale[b];
    }
    return count;
  }
};
int main(int argc, char **argv) {
  if (argc != 2)
    return 1;
  string base = argv[1], line;
  ifstream pop(base + "/ten_populations.csv"), blocks(base + "/ten_blocks.csv");
  Cell c[3][2];
  getline(pop, line);
  for (int f = 0; f < 2; f++) {
    getline(pop, line);
    replace(line.begin(), line.end(), ',', ' ');
    istringstream input(line);
    int M, F, T, r, k, len, num, H;
    Z xw, A, B, C;
    input >> M >> F >> T >> r >> k >> xw >> len >> num >> H >> A >> B >> C;
    assert(M == m && F == f && T == t && len == L && r == 130 && k == 108);
    Z base_y = xw;
    int a = 0;
    for (int i = 0; i < t; i++) {
      bool odd = advance(base_y);
      assert(odd == (i != t - 2 - 2 * f && i != t - 1 - 2 * f));
      a += odd;
      assert(pow3(a) >= two(i + 1));
    }
    Z inc = pow3(a), first = base_y + L * inc;
    W step = 0, z = 0;
    for (int i = 127; i >= 0; i--) {
      step = 2 * step + mpz_tstbit(inc.get_mpz_t(), i);
      z = 2 * z + mpz_tstbit(first.get_mpz_t(), i);
    }
    int rows = 0, high = 0;
    int gate[n + 1] = {};
    for (int i = 1; i <= n; i++)
      gate[i] = gate[i - 1] + int(pow3(gate[i - 1]) < two(i));
    Z sx = 0, sy = 0, sz = 0;
    for (int i = 0; i < L; i++, z += step) {
      // 120 decisions from time 72 are determined by 120 low bits.
      W u = z;
      int R = a;
      for (int j = t; j < n; j++) {
        W bit = u & 1;
        R += bit;
        u = (u >> 1) + (bit ? u + 1 : 0);
      }
      if (R != r)
        continue;
      Z x = xw + (Z(i + L) << t), y = x;
      int w = 0;
      bool ok = true;
      for (int j = 1; j <= n; j++) {
        w += advance(y);
        ok &= w >= gate[j];
      }
      assert(w == r);
      if (!ok)
        continue;
      ++rows;
      sx += x;
      sy += y;
      bool on = true;
      for (int j = 0; j < n; j++) {
        if (j < 3 && on) {
          Z D = two(n + j + 1 - t);
          Z phase = ((y << (n + j - t)) - pow3(w) * (i + L)) & (D - 1);
          Z b = 8 * phase / D;
          int bit = mpz_odd_p(y.get_mpz_t());
          c[j][f].add(i, b.get_ui(), bit);
          on = bit && b == 3;
        }
        w += advance(y);
      }
      high += w - r >= k;
      sz += y;
    }
    assert(A == sx && B == sy && C == sz && H == high && num == rows);
    cout << "Checked " << L << " lifts, " << rows << " retained, prefix " << f
         << endl;
    for (auto &q : c)
      q[f].finish();
  }
  int count = 0;
  getline(blocks, line);
  while (getline(blocks, line)) {
    replace(line.begin(), line.end(), ',', ' ');
    istringstream input(line);
    int j, group, side, rank, g;
    U weight;
    input >> j >> group >> side >> rank >> g >> weight;
    assert(weight == c[j][0].gap(g) + c[j][1].gap(g));
    count++;
  }
  assert(count == 2176);
  cout << "Checked all " << count << " comparison entries by direct lookup.\n";
}
