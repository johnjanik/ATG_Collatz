// Whole-prefix sampling. At an admitted word, enumerate every lift once.
// Input ranks use lexicographic parity order, even digit first.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <omp.h>
#include <vector>
namespace {
using U = uint64_t;
using W = unsigned __int128;
constexpr int D = 241, T = 46;
int m, t, L, threshold, gate[D], last;
U ways[T][T + 1], inv[T];
W powers[T];
struct Step {
    unsigned mul, add;
    int weight, need;
    unsigned bits;
};
struct Table {
    int len, mask;
    std::vector<Step> a;
    void init(int start, int width) {
        len = width;
        mask = (1 << len) - 1;
        a.resize(1 << len);
        for (int x = 0; x <= mask; x++) {
            unsigned y = x, bits = 0;
            int w = 0, v = 0;
            for (int j = 0; j < len; ++j) {
                bits |= (y & 1) << j;
                w += y & 1;
                v = std::max(v, gate[start + j + 1] - w);
                y = y & 1 ? (3 * y + 1) / 2 : y / 2;
            }
            a[x] = {unsigned(powers[w]), y, w, v, bits};
        }
    }
};
Table lift;
std::vector<Table> past, post;
std::vector<int> allowed[T];
std::vector<int> phase;
void tables(std::vector<Table> &v, int a, int b) {
    v.clear();
    while (a < b) {
        int count = std::min(b - a, 11);
        v.emplace_back();
        v.back().init(a, count);
        a += count;
    }
}
void setup() {
    t = 3 * m / 4;
    L = 1 << (m - t);
    for (int j = 0; j <= t; j++) {
        powers[j] = j ? powers[j - 1] * 3 : 1;
        inv[j] = 1;
        for (int i = 0; i < 6; i++)
            inv[j] *= 2 - inv[j] * U(powers[j]);
        ways[t][j] = j >= gate[t];
    }
    for (int j = t - 1; j >= 0; j--)
        for (int u = 0; u <= j; u++)
            ways[j][u] = u < gate[j] ? 0 : ways[j + 1][u] + ways[j + 1][u + 1];
    lift.init(t, m - t);
    for (int u = 0; u <= t; u++) {
        allowed[u].clear();
        for (int a = 0; a < L; a++)
            if (lift.a[a].need <= u)
                allowed[u].push_back(a);
    }
    tables(past, m, 2 * m);
    tables(post, 2 * m, 4 * m);
    W p = 1;
    for (int i = 0; i < gate[2 * m]; ++i)
        p *= 3;
    int e = 2 * m + 1 - t;
    phase.resize(L);
    for (int v = 0; v < L; v++)
        phase[v] = int((-p * (v + L)) >> (e - 3)) & 7;
}
struct Total {
    U samples = 0, n = 0, high = 0, sumY = 0, sumZ = 0, root = 0, good = 0, odd = 0, occupied = 0,
      off = 0, diag = 0;
    W off2 = 0;
    void add(const Total &b) {
        samples += b.samples;
        n += b.n;
        high += b.high;
        sumY += b.sumY;
        sumZ += b.sumZ;
        root += b.root;
        good += b.good;
        odd += b.odd;
        occupied += b.occupied;
        off += b.off;
        diag += b.diag;
        off2 += b.off2;
    }
};
struct Gap {
    U n = 0, same = 0, value = 0, square = 0, support = 0;
    void add(const Gap &b) {
        n += b.n;
        same += b.same;
        value += b.value;
        square += b.square;
        support += b.support;
    }
};
struct Continuation {
    W bits;
    int r;
    bool restricted;
};
struct Flow {
    unsigned even = 0, odd = 0, good_even = 0, good_odd = 0;
};
constexpr int STEPS = 120;
struct Scanner {
    std::vector<Flow> flows;
    std::vector<Continuation> history;
    void collect(bool sparse) {
        for (auto row : history) {
            int a = 0;
            auto *p = flows.data() + (row.r - gate[2 * m]) * STEPS * STEPS;
            bool keep = sparse && row.restricted;
            for (int i = 0; i < 2 * m; ++i) {
                unsigned b = row.bits & 1;
                auto &x = p[i * STEPS + a];
                x.even += 1 - b;
                x.odd += b;
                x.good_even += keep && !b;
                x.good_odd += keep && b;
                a += b;
                row.bits >>= 1;
            }
        }
        history.clear();
    }

    std::vector<Gap> g;
    std::vector<unsigned> value, counts, agree;
    std::vector<int> touched, cell[8];
    Total stats;
    Scanner() : flows(10 * STEPS * STEPS), g(L), value(L), counts(L), agree(L) {}
    void vote(W y, int r, int v) {
        ++stats.n;
        stats.sumY += U(y);
        // One low 64-bit limb and two upper limbs. Each chunk is exact.
        U lo = U(y);
        W hi = y >> 64;
        bool ok = true;
        int R = r, offset = 0;
        W bits = 0;
        for (const auto &z : post) {
            auto s = z.a[lo & z.mask];
            bits |= W(s.bits) << offset;
            offset += z.len;
            ok &= R >= s.need;
            R += s.weight;
            U low = (lo >> z.len) | (U(hi) << (64 - z.len));
            W w = W(low) * s.mul + s.add;
            hi = (hi >> z.len) * s.mul + (w >> 64);
            lo = U(w);
        }
        history.push_back({bits, r, ok && R >= last});
        stats.sumZ += lo;
        stats.high += R - r >= threshold;
        if (r == gate[2 * m]) {
            ++stats.root;
            if (ok && R >= last)
                cell[phase[v] ^ (int(y & 1) * 4)].push_back(2 * v + int(y & 1));
        }
    }
    void prefix(U rank) {
        assert(rank < ways[0][0]);
        W y = 0;
        int u = 0;
        for (int i = 0; i < t; ++i) {
            U zero = ways[i + 1][u];
            int odd = rank >= zero;
            if (odd)
                rank -= zero;
            if ((y & 1) != unsigned(odd))
                y += powers[u];
            y = odd ? (3 * y + 1) / 2 : y / 2;
            u += odd;
        }
        assert(!rank);
        ++stats.samples;
        U before = stats.n;
        for (int a : allowed[u]) {
            int v = ((a - U(y)) * inv[u]) & (L - 1);
            auto s = lift.a[a];
            W x = ((y + powers[u] * (v + L)) >> lift.len) * s.mul + s.add;
            int r = u + s.weight;
            bool ok = true;
            for (const auto &chunk : past) {
                auto b = chunk.a[U(x) & chunk.mask];
                if (r < b.need || 5 * (r + b.weight) >= 7 * m) {
                    ok = false;
                    break;
                }
                r += b.weight;
                x = (x >> chunk.len) * b.mul + b.add;
            }
            if (ok)
                vote(x, r, v);
        }
        collect(stats.n - before < unsigned(L));
        if (stats.n - before == unsigned(L)) {
            for (auto &v : cell)
                v.clear();
            return;
        }
        U off = 0;
        for (auto &v : cell) {
            if (v.empty())
                continue;
            int size = v.size();
            stats.good += size;
            ++stats.occupied;
            unsigned scale = size == 1 ? L : L >> (32 - __builtin_clz(unsigned(size - 1)));
            off += U(size) * (size - 1) * scale;
            stats.diag += U(size) * scale;
            for (int i = 0; i < size; i++) {
                int a = v[i];
                stats.odd += a & 1;
                for (int j = 0; j < i; j++) {
                    int b = v[j], gap = std::abs((a >> 1) - (b >> 1));
                    if (!value[gap])
                        touched.push_back(gap);
                    value[gap] += 2 * scale;
                    counts[gap] += 2;
                    agree[gap] += 2 * (!((a ^ b) & 1));
                }
            }
            v.clear();
        }
        stats.off += off;
        stats.off2 += W(off) * off;
        for (int a : touched) {
            auto &z = g[a];
            z.n += counts[a];
            z.same += agree[a];
            z.value += value[a];
            z.square += U(value[a]) * value[a];
            ++z.support;
            counts[a] = agree[a] = value[a] = 0;
        }
        touched.clear();
    }
};
void printwide(W x) {
    if (x >= 10)
        printwide(x / 10);
    std::cout << int(x % 10);
}
void run(int fold, const std::vector<U> &ranks) {
    auto start = omp_get_wtime();
    int nt = std::min(2, omp_get_max_threads());
    std::vector<Scanner> v(nt);
#pragma omp parallel for schedule(dynamic, 32) num_threads(nt)
    for (int i = 0; i < int(ranks.size()); ++i)
        v[omp_get_thread_num()].prefix(ranks[i]);
    auto &s = v[0].stats;
    for (int j = 1; j < nt; ++j) {
        s.add(v[j].stats);
        for (int a = 1; a < L; ++a)
            v[0].g[a].add(v[j].g[a]);
    }
    std::cout << "sample," << m << ',' << fold << ',' << gate[2 * m] << ',' << ways[0][0] << ','
              << s.samples << ',' << s.n << ',' << s.high << ',' << s.sumY << ',' << s.sumZ << ','
              << s.root << ',' << s.good << ',' << s.odd << ',' << s.occupied << ',' << s.diag
              << ',' << s.off << ',';
    printwide(s.off2);
    std::cout << '\n';
    for (int a = 1; a < L; ++a) {
        auto &z = v[0].g[a];
        if (z.value)
            std::cout << "gap," << m << ',' << fold << ',' << a << ',' << z.n << ',' << z.same
                      << ',' << z.value << ',' << z.square << ',' << z.support << '\n';
    }
    for (int u = 0; u < 10; u++)
        for (int i = 0; i < 2 * m; i++)
            for (int a = 0; a <= i; a++) {
                U e = 0, o = 0, eg = 0, og = 0;
                for (const auto &sc : v) {
                    auto x = sc.flows[(u * STEPS + i) * STEPS + a];
                    e += x.even;
                    o += x.odd;
                    eg += x.good_even;
                    og += x.good_odd;
                }
                if (e + o)
                    std::cout << "flow," << m << ',' << fold << ',' << u + gate[2 * m] << ',' << i
                              << ',' << a << ',' << e << ',' << o << ',' << eg << ',' << og << '\n';
            }
    std::cout.flush();
    std::cerr << "m=" << m << " fold=" << fold << " R=" << ways[0][0] << " S votes=" << s.n
              << " seconds=" << omp_get_wtime() - start << '\n';
}
} // namespace
int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    for (int fold, n; std::cin >> m >> threshold;) {
        assert(m >= 16 && m <= 60 && !(m % 4));
        for (int i = 1; i <= 4 * m; ++i)
            std::cin >> gate[i];
        std::cin >> last >> fold >> n;
        assert(n >= 1 && n <= 65536);
        setup();
        std::vector<U> ranks(n);
        for (auto &x : ranks)
            if (!(std::cin >> x))
                return 1;
        run(fold, ranks);
    }
}
