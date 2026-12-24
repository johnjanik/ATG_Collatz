// Joint remainder search for distinct Collatz endpoints.
// Mode 1 requires Psi>1 and one shared remainder on the prefix grid.
// Mode 2 keeps the graph but drops the shared-remainder test (control).
// Mode 0 keeps the common remainder and omits the Psi test (small checks).
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

using W = __int128;
using Bits = unsigned __int128;
using U = std::uint64_t;
constexpr int bound = 124, capacity = 8192;
namespace {
int m, k, h, target, mode, period;
W Q, D, H;
W three[bound], upper[bound], lower[bound][bound], term[bound][bound];
int need[bound];
struct Label {
    W offset, raw;
    int lift;
};
struct State {
    Bits state;
    W diff;
    int id, weight;
};
Label labels[capacity];
State active[bound][capacity];
bool compatible[capacity][capacity];
U counts[bound], visits[bound];
int nlabels;
static_assert(bound > 122);
W smooth(W a) {
    if (!a)
        throw std::logic_error("zero");
    if (a < 0)
        a = -a;
    W z = a;
    while (z % 2 == 0)
        z /= 2;
    while (z % 3 == 0)
        z /= 3;
    return a / z;
}
// The caller orders labels by increasing v. Compare core(dv)*|dc| > D*sm(dx)
// without forming either large product. Here |dc| < 27 D and 27*3^77 < 2^127.
bool pass(const Label &a, const Label &b) {
    int dv = a.lift - b.lift;
    W dx = a.offset - b.offset;
    W dc = a.raw - b.raw;
    if (dv % period == 0 || dx == 0 || dc == 0)
        return false;
    if (!mode)
        return true;
    if (dc < 0)
        dc = -dc;
    int core = dv / smooth(dv);
    W s = smooth(dx);
    if (s > 27 * core)
        return false;
    return dc > (D / core) * s + ((D % core) * s) / core;
}
void build_labels() {
    three[0] = 1;
    for (int j = 1; j <= k; j++)
        three[j] = 3 * three[j - 1];
    D = three[k];
    if (D < Q || D >= 2 * Q || D + 1 >= 256 * H)
        throw std::invalid_argument("Sieve lift range");
    for (int i = 0; i <= m; i++) {
        while (three[need[i]] < (W(1) << i))
            need[i]++;
        need[i] = std::max(need[i], k - m + i);
        for (int w = need[i]; w <= std::min(k, i); w++) {
            // Earliest possible remaining ones are consecutive.
            lower[i][w] = (three[k - w] - (W(1) << (k - w))) << i;
            if (w < k)
                term[i][w] = three[k - w - 1] << i;
        }
    }
    // Latest possible position of each one, using the slope at the preceding step.
    for (int j = k - 1; j >= 0; j--) {
        int i = m - k + j;
        while ((W(1) << i) > three[j])
            --i;
        upper[j] = upper[j + 1] + (three[k - j - 1] << i);
    }
    for (int v = 0; v * H <= D + upper[0] / Q; v++) {
        // Divide 2^(m+h)*v by D without forming the full numerator.
        W z = 0, r = v;
        if (r >= D)
            throw std::invalid_argument("Long division range");
        for (int i = 0; i < m + h; i++) {
            z *= 2;
            r *= 2;
            if (r >= D) {
                r -= D;
                ++z;
            }
        }
        for (int j = -1; r + D * j <= upper[0]; j++) {
            W raw = r + D * j;
            if (raw + D <= lower[0][0])
                continue;
            if (nlabels == capacity)
                throw std::overflow_error("Too many labels");
            labels[nlabels] = {z - j, raw, v};
            active[0][nlabels] = {Bits(z - j), raw, nlabels, 0};
            ++nlabels;
        }
    }
    for (int i = 0; i < nlabels; i++) {
        for (int j = 0; j < i; j++) {
            bool ok = pass(labels[i], labels[j]);
            compatible[i][j] = compatible[j][i] = ok;
        }
    }
}

// Local bit positions remain valid down this subtree since labels only drop out.
// Each branch keeps the exact intersection [l,r] of rounded remainder intervals.
struct Graph {
    W lo[64], hi[64];
    U edge[64], parts[3];
    int index[capacity];
    bool clique(U vertices, int n, W l, W r) {
        if (__builtin_popcountll(vertices) < n)
            return false;
        if (n == 1) {
            while (vertices) {
                int v = __builtin_ctzll(vertices);
                vertices &= vertices - 1;
                if (lo[v] <= r && hi[v] >= l)
                    return true;
            }
            return false;
        }
        // Greedily remove n-1 independent sets. Every n-clique uses a vertex
        // of the remainder. Branch on its first such vertex, leaving other
        // unchosen vertices, including the colored ones, eligible below.
        U rest = vertices;
        for (int i = 1; i < n; i++) {
            U tmp = rest;
            while (tmp) {
                int v = __builtin_ctzll(tmp);
                rest ^= U(1) << v;
                tmp = (tmp & (tmp - 1)) & ~edge[v];
            }
            if (!rest)
                return false;
        }
        while (rest) {
            int v = __builtin_ctzll(rest);
            rest &= rest - 1;
            vertices ^= U(1) << v;
            U nxt = vertices & edge[v];
            if (__builtin_popcountll(nxt) >= n - 1) {
                W a = std::max(l, lo[v]), b = std::min(r, hi[v]);
                if (a <= b && clique(nxt, n - 1, a, b))
                    return true;
            }
        }
        return false;
    }
    void init(int level, int size) {
        parts[0] = parts[1] = parts[2] = 0;
        auto *ss = active[level];
        for (int i = 0; i < size; i++) {
            int id = ss[i].id;
            index[id] = i;
            parts[labels[id].lift % 3] |= U(1) << i;
            const bool *row = compatible[id];
            U e = 0;
            for (int j = 0; j < size; j++)
                e |= U(row[ss[j].id]) << j;
            edge[i] = e;
        }
    }
    bool run(int level, int size, W a) {
        auto *ss = active[level];
        W mask = (W(1) << level) - 1;
        W base = W((Bits(-a) * Bits(D)) & Bits(mask));
        U ids = 0;
        for (int j = 0; j < size; j++) {
            const auto &u = ss[j];
            int i = index[u.id];
            // phi = Q*c-D*A = -D*a (mod 2^level). Each interval has the same
            // grid, so a nonempty intersection contains a grid point.
            if (mode == 2) {
                lo[i] = 0;
                hi[i] = D - 1;
                ids |= U(1) << i;
                continue;
            }
            W low = std::max(W(0), lower[level][u.weight] - u.diff);
            W high = std::min(D - 1, upper[u.weight] - u.diff);
            lo[i] = low + ((base - low) & mask);
            hi[i] = high - ((high - base) & mask);
            if (lo[i] <= hi[i])
                ids |= U(1) << i;
        }
        for (int f = 0; f < 3; f++) {
            if (clique(ids & ~parts[f], target, 0, D - 1))
                return true;
        }
        return false;
    }
};
Graph g;
void visit(int i, int count, W a, bool indexed) {
    State *states = active[i];
    if (++visits[i] == 0)
        throw std::overflow_error("Visited count");
    // Skip the graph test on long lists. Every such node survives.
    if (count <= 64) {
        if (!indexed) {
            g.init(i, count);
            indexed = true;
        }
        if (!g.run(i, count, a))
            return;
    }
    if (++counts[i] == 0)
        throw std::overflow_error("Level count");
    if (i == m)
        return;
    for (int b = 0; b <= 1; b++) {
        int next = 0;
        for (int j = 0; j < count; ++j) {
            auto [z, c, id, w] = states[j];
            // Low bits suffice. At least 128-i bits are still exact after i shifts.
            Bits t = z + (b ? three[w] : 0);
            if (t & 1) {
                if (w >= k)
                    continue;
                t = (3 * t + 1) >> 1;
                c -= term[i][w++];
            } else
                t >>= 1;
            if (w < need[i + 1] || c > upper[w] || c + D <= lower[i + 1][w])
                continue;
            active[i + 1][next++] = {t, c, id, w};
        }
        if (next >= target)
            visit(i + 1, next, a + (W(b) << i), indexed);
    }
}
} // namespace
int main(int argc, char **argv) {
    if (argc == 2 && std::string(argv[1]) == "--test-graphs") {
        int size, request;
        while (std::cin >> size >> request) {
            if (size < 1 || size > 63 || request < 1 || request > size)
                throw std::invalid_argument("test graph size");
            for (int i = 0; i < size; i++) {
                int l, r;
                if (!(std::cin >> l >> r >> g.edge[i]) || l < 0 || l > r || r > 1000)
                    throw std::invalid_argument("test interval");
                g.lo[i] = l;
                g.hi[i] = r;
            }
            std::cout << g.clique((U(1) << size) - 1, request, 0, 1000) << "\n";
        }
        return 0;
    }
    if (argc != 6)
        throw std::invalid_argument("m k h target mode");
    m = std::stoi(argv[1]);
    k = std::stoi(argv[2]);
    h = std::stoi(argv[3]);
    target = std::stoi(argv[4]);
    mode = std::stoi(argv[5]);
    if (m < 8 || m > 122 || k < 1 || k > 77 || k > m || h < m - 7 || h > m ||
        target < 2 || target > 9 || mode < 0 || mode > 2)
        throw std::invalid_argument("parameter range");
    Q = W(1) << m;
    H = W(1) << h;
    period = 1 << (m - h);
    build_labels();
    visit(0, nlabels, 0, false);
    for (int i = 0; i <= m; i++)
        std::cout << m << "," << k << "," << h << "," << target << "," << mode << ","
                  << nlabels << "," << i << "," << visits[i] << "," << counts[i] << "\n";
}
