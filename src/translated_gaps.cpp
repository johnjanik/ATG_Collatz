// Complete J=32 census for m=16..38 and the first four queries at 39..42, using the shell and height parameters
// of sparse_siblings.py. A prefix belongs to one worker and one batch.
// Neither coincident endpoints nor multiple votes at one gap are merged.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <omp.h>
#include <vector>

namespace {
using U = uint64_t;
using Wide = unsigned __int128;
constexpr int R = 169, LMAX = 2048, BATCH = 65536;
int m, t, L, levels, target, need[R], terminal;
U p3[32], inv[32];
struct Chunk {
    int width, mask;
    struct Entry {
        unsigned mul, add, bits;
        int weight, required;
    };
    std::vector<Entry> table;
    void setup(int start, int len) {
        width = len;
        mask = (1 << len) - 1;
        table.resize(1 << len);
        for (int a = 0; a <= mask; ++a) {
            unsigned y = a, bits = 0;
            int w = 0, required = 0;
            for (int i = 0; i < len; ++i) {
                bits |= (y & 1) << i;
                w += y & 1;
                required = std::max(required, need[start + i + 1] - w);
                y = y & 1 ? (3 * y + 1) / 2 : y / 2;
            }
            table[a] = {unsigned(p3[w]), y, bits, w, required};
        }
    }
};
Chunk first, lift, early[4], late[8];
std::vector<int> allowed[32];
std::vector<uint8_t> bin;
struct Gap {
    U count = 0, same = 0, scaled = 0;
    uint32_t prefixes = 0, last = 0;
};
struct Row {
    U lo;
    uint32_t hi;
    uint16_t v;
    uint8_t r, stop;
};
struct Scanner {
    std::vector<Gap> bins;
    std::vector<Row> rows;
    std::vector<int> cuts;
    int members[R * 8][LMAX], filled[R * 8]{}, keys[LMAX];
    U N = 0, B = 0, sumY = 0, sumZ = 0, good = 0, good_high = 0;
    uint32_t start_id = 1;
    Scanner() : bins(levels * R * L), cuts{0} { rows.reserve(BATCH + LMAX); }
    void flush() {
        int end = cuts.size() - 1;
        if (!end)
            return;
        // Work time by time within batches, leaving the current gap arrays hot.
        for (int i = 0; i < levels; ++i) {
            auto *dest = bins.data() + i * R * L;
            auto *ph = bin.data() + i * R * L;
            for (int w = 0; w < end; ++w) {
                int nk = 0;
                for (int a = cuts[w]; a < cuts[w + 1]; ++a) {
                    Row &x = rows[a];
                    if (i >= x.stop)
                        continue;
                    unsigned odd = x.lo & 1;
                    // q=floor(8*{odd/2 - omega*v}) in the original lift labels.
                    int key = (x.r << 3) + (ph[x.r * L + x.v] ^ (odd << 2));
                    int &z = filled[key];
                    if (z == 0)
                        keys[nk++] = key;
                    members[key][z++] = 2 * x.v + odd;
                    x.r += odd;
                    x.lo = (x.lo >> 1) | (U(x.hi) << 63);
                    x.hi >>= 1;
                }
                uint32_t id = start_id + w;
                for (int h = 0; h < nk; ++h) {
                    int key = keys[h], r = key >> 3, z = filled[key];
                    filled[key] = 0;
                    U value = z == 1 ? L : L >> (32 - __builtin_clz(unsigned(z - 1)));
                    Gap *g = dest + r * L;
                    g->count += z;
                    g->same += z;
                    g->scaled += z * value;
                    if (g->last != id) {
                        g->last = id;
                        ++g->prefixes;
                    }
                    const int *v = members[key];
                    for (int a = 1; a < z; ++a) {
                        for (int b = 0; b < a; ++b) {
                            int gap = std::abs((v[a] >> 1) - (v[b] >> 1));
                            auto &f = g[gap];
                            f.count += 2;
                            f.same += 2 * (!((v[a] ^ v[b]) & 1));
                            f.scaled += 2 * value;
                            f.prefixes += f.last != id;
                            f.last = id;
                        }
                    }
                }
            }
        }
        start_id += end;
        cuts.resize(1);
        rows.clear();
    }
    bool finish(Wide y, int r, int v) {
        ++N;
        sumY += U(y);
        int w = 0, stop = 2 * m;
        bool ok = true;
        Wide bits = 0;
        for (int j = 0; j < 8; ++j) {
            const auto &c = late[j];
            auto a = c.table[U(y) & c.mask];
            int i = j * m / 4;
            if (w + 2 * m - i < target)
                stop = std::min(i, stop);
            ok &= r + w >= a.required;
            bits |= Wide(a.bits) << i;
            w += a.weight;
            y = (y >> c.width) * a.mul + a.add;
        }
        sumZ += U(y);
        B += w >= target;
        if (!ok || r + w < terminal)
            return false;
        rows.push_back({U(bits), uint32_t(bits >> 64), uint16_t(v - L), uint8_t(r), uint8_t(stop)});
        return w >= target;
    }
    void visit(int i, int u, U y) {
        if (i < t) {
            for (int b = 0; b < 2; ++b) {
                if (u + b < need[i + 1])
                    continue;
                U x = y + ((y & 1) ^ b) * p3[u];
                visit(i + 1, u + b, b ? (3 * x + 1) / 2 : x / 2);
            }
            return;
        }
        int size = 0, hits = 0;
        // At this prefix X_t=y+3^u v. Enumerate in increasing X_t mod L.
        for (int a : allowed[u]) {
            int v = L + (((a - y) * inv[u]) & (L - 1));
            auto x = lift.table[a];
            Wide state = ((Wide(y) + Wide(p3[u]) * v) >> lift.width) * x.mul + x.add;
            int r = u + x.weight;
            bool ok = true;
            for (const auto &chunk : early) {
                auto step = chunk.table[U(state) & chunk.mask];
                if (r < step.required) {
                    ok = false;
                    break;
                }
                r += step.weight;
                state = (state >> chunk.width) * step.mul + step.add;
            }
            if (ok && 5 * r < 7 * m) {
                ++size;
                hits += finish(state, r, v);
            }
        }
        if (size == L)
            rows.resize(cuts.back()); // equivalent sparse test on these shells
        if (int(rows.size()) != cuts.back()) {
            good += rows.size() - cuts.back();
            good_high += hits;
            cuts.push_back(int(rows.size()));
            if (rows.size() >= BATCH)
                flush();
        }
    }
};
void run() {
    double start = omp_get_wtime();
    levels = m > 38 ? 4 : 2 * m;
    t = 3 * m / 4;
    L = 1 << (m - t);
    first.setup(0, 10);
    lift.setup(t, m - t);
    for (int u = 0; u <= t; ++u) {
        allowed[u].clear();
        for (int a = 0; a < L; ++a)
            if (lift.table[a].required <= u)
                allowed[u].push_back(a);
    }
    for (int j = 0; j < 4; ++j)
        early[j].setup(m + j * m / 4, (j + 1) * m / 4 - j * m / 4);
    for (int j = 0; j < 8; ++j)
        late[j].setup(2 * m + j * m / 4, (j + 1) * m / 4 - j * m / 4);
    bin.resize(levels * R * L);
    for (int i = 0; i < levels; ++i) {
        int D = 2 * m + i + 1 - t;
        assert(3 <= D && D < 128);
        Wide power = 1;
        for (int r = 0; r < R; ++r, power *= 3)
            for (int a = 0; a < L; ++a)
                bin[(i * R + r) * L + a] = ((-power * (L + a)) >> (D - 3)) & 7;
    }
    int nt = std::min(2, omp_get_max_threads());
    std::vector<Scanner> workers(nt);
#pragma omp parallel num_threads(nt)
    {
        auto &z = workers[omp_get_thread_num()];
#pragma omp for schedule(dynamic, 1) nowait
        for (int a = 0; a <= first.mask; ++a) {
            auto x = first.table[a];
            if (!x.required)
                z.visit(10, x.weight, x.add);
        }
        z.flush();
    }
    U n = 0, b = 0, y = 0, z = 0, f = 0, h = 0;
    for (const auto &w : workers) {
        n += w.N;
        b += w.B;
        y += w.sumY;
        z += w.sumZ;
        f += w.good;
        h += w.good_high;
    }
    std::cout << "shell," << m << ',' << n << ',' << b << ',' << y << ',' << z << ',' << f << ','
              << h << '\n';
    for (int i = 0; i < levels; ++i)
        for (int r = 0; r < R; ++r)
            for (int g = 0; g < L; ++g) {
                Gap a;
                for (const auto &w : workers) {
                    const Gap &x = w.bins[(i * R + r) * L + g];
                    a.count += x.count;
                    a.same += x.same;
                    a.scaled += x.scaled;
                    a.prefixes += x.prefixes;
                }
                if (a.count)
                    std::cout << m << ',' << i + 2 * m << ',' << r << ',' << g << ',' << a.count
                              << ',' << a.same << ',' << a.scaled << ',' << a.prefixes << '\n';
            }
    std::cout.flush();
    std::cerr << "m=" << m << " N=" << n << " good=" << f << " time=" << omp_get_wtime() - start
              << " s\n";
}
} // namespace
int main() {
    std::ios::sync_with_stdio(false);
    for (int i = 0; i < 32; ++i) {
        p3[i] = i ? p3[i - 1] * 3 : 1;
        inv[i] = 1;
        for (int j = 0; j < 6; ++j)
            inv[i] *= 2 - inv[i] * p3[i];
    }
    while (std::cin >> m >> target) {
        if (m < 16 || m > 42)
            return 1;
        for (int i = 1; i <= 4 * m; ++i)
            if (!(std::cin >> need[i]))
                return 1;
        if (!(std::cin >> terminal))
            return 1;
        run();
    }
}
