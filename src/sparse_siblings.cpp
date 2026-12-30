// Complete grouped census. A prefix is a residue mod 2^t, with all its
// original starts retained. Output tables use the key in column zero.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <omp.h>
#include <vector>

namespace {
using U = uint64_t;
using Big = unsigned __int128;
constexpr int B = 8, MAX_ROWS = 1024, MAX_H = 5;
int m, t, k, cap, need[77], floor_need[153], end_need;
U power[30]{1};
struct Item {
    unsigned add, mul, odd, bits;
    int minimum;
};
struct Table {
    int length, mask;
    std::vector<Item> items;
    void init(int a, int len, bool future = false) {
        items.clear();
        length = len;
        mask = (1 << len) - 1;
        for (int x = 0; x <= mask; ++x) {
            unsigned y = x, w = 0, bits = 0;
            int lo = 0;
            for (int i = 0; i < len; ++i) {
                int b = y & 1;
                bits |= b << i;
                w += b;
                y = b ? (3 * y + 1) / 2 : y / 2;
                if (a >= 0)
                    lo = std::max(lo, (future ? floor_need : need)[a + i + 1] - int(w));
            }
            items.push_back({y, unsigned(power[w]), w, bits, lo});
        }
    }
};
Table first, lift, past[4], block[B];
std::vector<int> allowed[30];
U inverse[30];

struct Bin {
    U n = 0, high = 0;
    void add(const Bin &x) {
        n += x.n;
        high += x.high;
    }
};
struct Parent {
    U votes = 0, odd = 0, cells = 0, local = 0, pos = 0, unsigned_pairs = 0, marked = 0, large = 0,
      large_marked = 0, peak = 0;
    void include(unsigned u, unsigned v) {
        U z = u + v, a = (u > v ? u - v : v - u);
        bool pass = 12 * v > 13 * u;
        votes += z;
        odd += v;
        ++cells;
        local += a * a;
        pos += (v > u) * a;
        unsigned_pairs += z * z;
        marked += pass * z;
        large += (z >= 16) * z;
        large_marked += (z >= 16 && pass) * z;
        peak = std::max(peak, z);
    }
    void add(const Parent &x) {
        votes += x.votes;
        odd += x.odd;
        cells += x.cells;
        local += x.local;
        pos += x.pos;
        unsigned_pairs += x.unsigned_pairs;
        marked += x.marked;
        large += x.large;
        large_marked += x.large_marked;
        peak = std::max(peak, x.peak);
    }
};
struct Size {
    U n = 0, diff2 = 0, positive = 0, marked = 0, odd = 0, strong = 0;
    void add(const Size &x) {
        n += x.n;
        diff2 += x.diff2;
        positive += x.positive;
        marked += x.marked;
        odd += x.odd;
        strong += x.strong;
    }
};
struct Record {
    unsigned short idx[B];
    unsigned char weight[B];
    unsigned short v;
    unsigned char low[2];
    bool hit, good;
};

// Exploratory statistics. Each answer cell stores both child counts.
struct Split {
    unsigned e = 0, o = 0;
    void vote(bool b) {
        e += !b;
        o += b;
    }
};
struct Score {
    U n = 0, cells = 0, L = 0, pairs = 0, positive2 = 0;
    void include(Split &s) {
        U z = s.e + s.o;
        int diff = int(s.o) - int(s.e);
        U square = U(int64_t(diff) * diff);
        n += z;
        ++cells;
        L += square;
        pairs += z * z;
        positive2 += (diff > 0) * square;
        s = {};
    }
    void add(const Score &q) {
        n += q.n;
        cells += q.cells;
        L += q.L;
        pairs += q.pairs;
        positive2 += q.positive2;
    }
    void print() const {
        std::cout << ',' << n << ',' << cells << ',' << L << ',' << pairs << ',' << positive2
                  << '\n';
    }
};
constexpr int HEIGHT = 3, stride = 1 << HEIGHT, MAX_STEPS = 153;
Big pow3[MAX_STEPS];
struct Gap {
    U count = 0, same = 0, scaled = 0;
};
struct Census {
    // One probe at the last bit of each outermost quarter. Positive
    // lift gaps store both orientations. Each diagonal is stored once.
    Gap gaps[2][MAX_STEPS][MAX_ROWS]{};
    int head[MAX_STEPS * 4 * 8]{}, link[MAX_ROWS]{}, keys[MAX_ROWS]{};
    void gap_counts(int end) {
        int j = end ? 7 : 0;
        int h = end ? block[j].length - 3 * block[j].length / 4 : block[j].length / 4;
        int a = end ? block[j].length - h : 0;
        int b = 2 * m + j * m / 4 + a;
        int d = h - 1, exponent = b + d + 1 - t;
        assert(h >= 1 && h <= 3 && exponent >= 3 && exponent < 128);
        int nk = 0;
        for (int i = 0; i < nr; ++i) {
            auto &z = rows[i];
            if (!z.good || z.idx[j] == MAX_ROWS)
                continue;
            int r = z.weight[j] + __builtin_popcount(z.idx[j] & ((1 << a) - 1));
            // q = floor(8 * {X_b/2^(d+1) - 3^r v/2^(b+d+1-t)}).
            // Taking bits of an unsigned difference implements reduction mod 1.
            Big phase = (Big(z.low[end]) << (exponent - h)) - pow3[r] * z.v;
            unsigned q = unsigned(phase >> (exponent - 3)) & 7;
            int c = (z.idx[j] >> a) & ((1 << d) - 1);
            int key = 32 * r + 8 * c + q;
            if (!head[key])
                keys[nk++] = key;
            link[i] = head[key];
            head[key] = i + 1;
        }
        for (int l = 0; l < nk; ++l) {
            int key = keys[l], r = key / 32;
            int size = 0;
            for (int i = head[key]; i; i = link[i - 1])
                ++size;
            int ceil_log = size == 1 ? 0 : 32 - __builtin_clz(unsigned(size - 1));
            U scale = cap >> ceil_log;
            auto &diag = gaps[end][r][0];
            diag.count += size;
            diag.same += size;
            diag.scaled += scale * size;
            for (int i = head[key]; i; i = link[i - 1]) {
                auto &x = rows[i - 1];
                for (int f = link[i - 1]; f; f = link[f - 1]) {
                    auto &y = rows[f - 1];
                    int g = std::abs(int(x.v) - int(y.v));
                    assert(g > 0 && g < cap);
                    bool same = !(((x.idx[j] ^ y.idx[j]) >> (a + d)) & 1);
                    auto &z = gaps[end][r][g];
                    z.count += 2;
                    z.same += 2 * same;
                    z.scaled += 2 * scale;
                }
            }
            head[key] = 0;
        }
    }

    Split partial[B][2][1 << MAX_H]{};
    Score folded[B][2][MAX_H]{}, quarters[B][4][HEIGHT]{};
    Split by_weight[MAX_STEPS * stride]{};
    int touched[MAX_STEPS * stride];
    U good = 0, good_high = 0;
    // The recursion fixes the low parity prefix. On completing depth
    // t-d, flush the votes at reading depth d in this one group.
    void flush(int i) {
        int d = t - i;
        if (d >= MAX_H)
            return;
        for (int j = 0; j < B; ++j)
            for (int b = 0; b < 2; ++b) {
                if (d >= (block[j].length + b) / 2)
                    continue;
                auto &acc = folded[j][b][d];
                for (int c = 1 << d; c < 2 << d; ++c) {
                    auto &q = partial[j][b][c];
                    if (q.e + q.o)
                        acc.include(q);
                }
            }
    }
    // Keep the original block eligibility in every quarter. Partition
    // by the weight BEFORE the quarter and process one w at a time.
    void quarter_counts() {
        for (int j = 0; j < B; ++j)
            for (int a = 0; a < 4; ++a) {
                int l = block[j].length;
                int left = a * l / 4, h = (a + 1) * l / 4 - left;
                assert(h <= HEIGHT);
                int n = 0;
                for (int i = 0; i < nr; ++i) {
                    auto &row = rows[i];
                    if (!row.good || row.idx[j] == MAX_ROWS)
                        continue;
                    int word = row.idx[j];
                    int w = row.weight[j] + __builtin_popcount(word & ((1 << left) - 1));
                    int x = word >> left;
                    for (int d = 0; d < h; ++d) {
                        int mask = 1 << d;
                        int idx = w * stride + mask + (x & (mask - 1));
                        auto &s = by_weight[idx];
                        if (!s.e && !s.o)
                            touched[n++] = idx;
                        s.vote(x & mask);
                    }
                }
                for (int i = 0; i < n; ++i) {
                    int idx = touched[i];
                    int d = 31 - __builtin_clz(idx % stride);
                    quarters[j][a][d].include(by_weight[idx]);
                }
            }
    }

    U N = 0, high = 0, Y = 0, Z = 0;
    Bin prefixes[30][MAX_ROWS + 1]{}, words[B][MAX_ROWS]{}, sparse[B][MAX_ROWS]{};
    Size sizes[MAX_ROWS + 1]{};
    Parent parents[B][2][1 << MAX_H]{};
    Record rows[MAX_ROWS];
    int nr = 0;
    void finish(Big y, int past_weight, unsigned v) {
        auto &row = rows[nr++];
        row.v = v;
        Y += U(y);
        row.good = true;
        int w = 0;
        for (int j = 0; j < B; ++j) {
            auto &tab = block[j];
            auto &s = tab.items[U(y) & tab.mask];
            if (j == 0)
                row.low[0] = U(y) & 7;
            if (j == 7) {
                Big value = y;
                for (int i = 0; i < 3 * tab.length / 4; ++i)
                    value = (value & 1) ? (3 * value + 1) / 2 : value / 2;
                row.low[1] = U(value) & 7;
            }
            row.weight[j] = past_weight + w;
            row.good &= past_weight + w >= s.minimum;
            row.idx[j] = (w + 2 * m - j * m / 4 >= k) ? s.bits : MAX_ROWS;
            y = (y >> tab.length) * s.mul + s.add;
            w += s.odd;
        }
        Z += U(y);
        row.hit = w >= k;
        row.good &= past_weight + w >= end_need;
    }
    // Build the two marginal histograms separately, keeping the eligible
    // population fixed at the original block entrance for both readings.
    void summarize(int u) {
        auto &f = prefixes[u][nr];
        ++f.n;
        if (!nr)
            return;
        N += nr;
        const bool sp = nr < cap;
        unsigned half[B][2][1 << MAX_H]{};
        for (int a = 0; a < nr; ++a) {
            auto &r = rows[a];
            good += sp && r.good;
            good_high += sp && r.good && r.hit;
            high += r.hit;
            f.high += r.hit;
            for (int j = 0; j < B; ++j) {
                int x = r.idx[j];
                if (x == MAX_ROWS) {
                    assert(!r.hit);
                    continue;
                }
                auto &v = words[j][x];
                ++v.n;
                v.high += r.hit;
                if (sp) {
                    auto &b = sparse[j][x];
                    ++b.n;
                    b.high += r.hit;
                    int h = block[j].length / 2;
                    ++half[j][0][x & ((1 << h) - 1)];
                    ++half[j][1][x >> h];
                }
            }
        }
        if (!sp)
            return;
        quarter_counts();
        gap_counts(0);
        gap_counts(1);
        for (int j = 0; j < B; ++j)
            for (int side = 0; side < 2; ++side) {
                unsigned *counts = half[j][side];
                int h = (block[j].length + side) / 2;
                assert(h <= MAX_H);
                // On these shells ceil(24 h / 25) equals h.
                for (int d = h - 1; d >= 0; --d) {
                    int width = 1 << d;
                    for (int i = 0; i < width; ++i) {
                        unsigned e = counts[side ? 2 * i : i],
                                 o = counts[side ? 2 * i + 1 : i + width];
                        unsigned z = e + o;
                        counts[i] = z;
                        if (!z)
                            continue;
                        parents[j][side][width + i].include(e, o);
                        auto &q = partial[j][side][width + i];
                        q.e += e;
                        q.o += o;
                        auto &c = sizes[z];
                        ++c.n;
                        int diff = int(o) - int(e);
                        c.diff2 += diff * diff;
                        c.positive += std::max(0, diff);
                        c.marked += 12 * o > 13 * e;
                        c.strong += 100000 * o > 52001 * z;
                        c.odd += o;
                    }
                }
            }
    }
    void visit(int i, int u, U y) {
        if (i < t) {
            for (int b = 0; b <= 1; ++b)
                if (u + b >= need[i + 1]) {
                    U x = y + ((y & 1) ^ b) * power[u];
                    visit(i + 1, u + b, b ? (3 * x + 1) / 2 : x / 2);
                }
            flush(i);
            return;
        }
        nr = 0;
        // y = T^t(x) for 0 <= x < 2^t. Actual states are y+3^u*v,
        // cap <= v < 2*cap. Iterate low states in their permuted order.
        for (int a : allowed[u]) {
            U v = cap + (((a - y) * inverse[u]) & lift.mask);
            auto &s = lift.items[a];
            Big state = ((y + Big(v) * power[u]) >> lift.length) * s.mul + s.add;
            int w = u + s.odd;
            bool ok = true;
            for (auto &tab : past) {
                auto &step = tab.items[U(state) & tab.mask];
                if (w < step.minimum) {
                    ok = false;
                    break;
                }
                state = (state >> tab.length) * step.mul + step.add;
                w += step.odd;
            }
            if (ok && 5 * w < 7 * m)
                finish(state, w, unsigned(v));
        }
        summarize(u);
        flush(i);
    }
    void combine(const Census &other) {
        for (int i = 0; i < 2; ++i)
            for (int r = 0; r < MAX_STEPS; ++r)
                for (int g = 0; g < cap; ++g) {
                    auto &x = gaps[i][r][g];
                    auto &y = other.gaps[i][r][g];
                    x.count += y.count;
                    x.same += y.same;
                    x.scaled += y.scaled;
                }
        good += other.good;
        good_high += other.good_high;
        for (int j = 0; j < B; ++j) {
            for (int b = 0; b < 2; ++b)
                for (int d = 0; d < MAX_H; ++d)
                    folded[j][b][d].add(other.folded[j][b][d]);
            for (int a = 0; a < 4; ++a)
                for (int d = 0; d < HEIGHT; ++d)
                    quarters[j][a][d].add(other.quarters[j][a][d]);
        }
        N += other.N;
        high += other.high;
        Y += other.Y;
        Z += other.Z;
        for (int z = 0; z <= cap; ++z) {
            sizes[z].add(other.sizes[z]);
            for (int w = 0; w <= t; ++w)
                prefixes[w][z].add(other.prefixes[w][z]);
        }
        for (int j = 0; j < B; ++j) {
            for (int w = 0; w <= block[j].mask; ++w) {
                words[j][w].add(other.words[j][w]);
                sparse[j][w].add(other.sparse[j][w]);
            }
            for (int b = 0; b < 2; ++b)
                for (int n = 1; n < 1 << MAX_H; ++n)
                    parents[j][b][n].add(other.parents[j][b][n]);
        }
    }
    void print() {
        std::cout << "shells," << m << ',' << t << ',' << N << ',' << high << ',' << Y << ',' << Z
                  << '\n';
        for (int w = 0; w <= t; ++w)
            for (int z = 0; z <= cap; ++z) {
                auto v = prefixes[w][z];
                if (v.n)
                    std::cout << "prefixes," << m << ',' << w << ',' << z << ',' << v.n << ','
                              << v.high << '\n';
            }
        for (int z = 1; z <= cap; ++z) {
            auto &v = sizes[z];
            if (v.n)
                std::cout << "sizes," << m << ',' << z << ',' << v.n << ',' << v.odd << ','
                          << v.diff2 << ',' << v.positive << ',' << v.marked << ',' << v.strong
                          << '\n';
        }
        for (int j = 0; j < B; ++j) {
            for (int w = 0; w <= block[j].mask; ++w) {
                auto &v = words[j][w];
                auto &b = sparse[j][w];
                std::cout << "words," << m << ',' << j << ',' << w << ',' << v.n << ',' << v.high
                          << ',' << b.n << ',' << b.high << '\n';
            }
            for (int b = 0; b < 2; ++b)
                for (int d = 0; d < (block[j].length + b) / 2; ++d)
                    for (int c = 0; c < 1 << d; ++c) {
                        auto &p = parents[j][b][(1 << d) + c];
                        std::cout << "parents," << m << ',' << j << ',' << b << ',' << d << ',' << c
                                  << ',' << p.votes << ',' << p.odd << ',' << p.cells << ','
                                  << p.local << ',' << p.pos << ',' << p.unsigned_pairs << ','
                                  << p.marked << ',' << p.large << ',' << p.large_marked << ','
                                  << p.peak << '\n';
                    }
        }
        std::cout << "floor," << m << ',' << good << ',' << good_high << '\n';
        for (int j = 0; j < B; ++j) {
            for (int b = 0; b < 2; ++b)
                for (int d = 0; d < (block[j].length + b) / 2; ++d) {
                    std::cout << "folded," << m << ',' << j << ',' << b << ',' << d;
                    folded[j][b][d].print();
                }
            for (int a = 0; a < 4; ++a)
                for (int d = 0; d < (a + 1) * block[j].length / 4 - a * block[j].length / 4; ++d) {
                    std::cout << "quarters," << m << ',' << j << ',' << a << ',' << d;
                    quarters[j][a][d].print();
                }
        }
        for (int i = 0; i < 2; ++i)
            for (int r = 0; r < MAX_STEPS; ++r)
                for (int g = 0; g < cap; ++g) {
                    auto &x = gaps[i][r][g];
                    if (x.count)
                        std::cout << "gaps," << m << ',' << i << ',' << r << ',' << g << ','
                                  << x.count << ',' << x.same << ',' << x.scaled << '\n';
                }
        std::cout.flush();
    }
};
void run() {
    double start = omp_get_wtime();
    t = 3 * m / 4;
    cap = 1 << (m - t);
    lift.init(t, m - t);
    first.init(0, 10);
    for (int w = 0; w <= t; ++w) {
        allowed[w].clear();
        for (int a = 0; a < cap; ++a)
            if (lift.items[a].minimum <= w)
                allowed[w].push_back(a);
    }
    for (int j = 0; j < 4; ++j)
        past[j].init(m + m * j / 4, m * (j + 1) / 4 - m * j / 4);
    for (int j = 0; j < B; ++j)
        block[j].init(2 * m + m * j / 4, m * (j + 1) / 4 - m * j / 4, true);
    int nt = std::min(2, omp_get_max_threads());
    std::vector<Census> workers(nt);
#pragma omp parallel for num_threads(nt) schedule(dynamic)
    for (int a = 0; a <= first.mask; ++a) {
        auto &x = first.items[a];
        if (!x.minimum)
            workers[omp_get_thread_num()].visit(10, x.odd, x.add);
    }
    for (int i = 1; i < nt; ++i)
        workers[0].combine(workers[i]);
    workers[0].print();
    std::cerr << "m=" << m << " N=" << workers[0].N << " time=" << omp_get_wtime() - start
              << " s\n";
}
} // namespace
int main() {
    for (int i = 0; i < 30; ++i) {
        power[i] = i ? power[i - 1] * 3 : 1;
        inverse[i] = 1;
        for (int j = 0; j < 6; ++j)
            inverse[i] *= 2 - inverse[i] * power[i];
    }
    pow3[0] = 1;
    for (int i = 1; i < MAX_STEPS; ++i)
        pow3[i] = pow3[i - 1] * 3;
    while (std::cin >> m >> k) {
        if (m < 16 || m > 38)
            return 1;
        for (int i = 1; i <= 2 * m; ++i)
            if (!(std::cin >> need[i]))
                return 1;
        for (int i = 2 * m + 1; i <= 4 * m; ++i)
            if (!(std::cin >> floor_need[i]))
                return 1;
        if (!(std::cin >> end_need))
            return 1;
        run();
    }
    return 0;
}
