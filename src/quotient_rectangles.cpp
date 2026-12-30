// Full positive shells. Two rows on a side have a common past suffix.
// All four cross pairs use the same set of positions, with exact end tests.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using U = std::uint64_t;
using Big = unsigned __int128;
constexpr int max_m = 38;
struct Row {
    Big z;
    U n, y, past, lo, hi, key;
};
struct Side {
    int i, j, depth;
    U eq;
};
struct Counts {
    U sides, merged, disjoint, ends, live, tickets, trace, binary, full, grids, different,
        mod6;
    int max_common;
};
std::vector<Row> rows;
U powers[max_m + 1], eligible, all_bits;
int m, tail, base, need[2 * max_m + 1], floor_at[2 * max_m + 1];
Counts hist[64];

int pop(U x) { return __builtin_popcountll(x); }
Big step(Big x) { return x & 1 ? (3 * x + 1) >> 1 : x >> 1; }

// A block of up to eight input parities is fixed by the low byte.
// The minimum incoming weight enforces *all* interior survival tests.
struct Chunk {
    U factor, offset, bits;
    int weight, minimum;
};
Chunk chunks[5][256];
void prepare_chunks() {
    for (int j = 0; j < m; j += 8) {
        int k = std::min(m - j, 8);
        for (int r = 0; r < (1 << k); ++r) {
            U x = r, bits = 0;
            int a = 0, minimum = 0;
            for (int i = 1; i <= k; ++i) {
                bits = 2 * bits + (x & 1);
                a += x & 1;
                x = U(step(x));
                minimum = std::max(minimum, need[m + j + i] - a);
            }
            chunks[j / 8][r] = {powers[a], x, bits, a, minimum};
        }
    }
}

// As in joint_selections.cpp, n is the low t-bit address, x = T^t n.
// The first m parity bits determine the entire start in the positive shell.
void visit(int t, int v, U n, U x, U past) {
    if (t < m) {
        for (int p = 0; p <= 1; ++p) {
            if (v + p < need[t + 1])
                continue;
            U bit = (x & 1) ^ p, y = x + bit * powers[v];
            visit(t + 1, v + p, n + (bit << t), p ? (3 * y + 1) >> 1 : y >> 1, 2 * past + p);
        }
        return;
    }
    n += U(1) << m;
    Big y = x + powers[v]; // (n+1)(3/2)^(2m) < 2^84 until the weight cutoff.
    for (int j = 0; j < m; j += 8) {
        int k = std::min(m - j, 8);
        auto &c = chunks[j / 8][U(y) & ((1 << k) - 1)];
        if (v < c.minimum)
            return;
        past = (past << k) + c.bits;
        v += c.weight;
        y = (y >> k) * c.factor + c.offset;
    }
    if (5 * v >= 7 * m)
        return;
    ++eligible;
    // By survival and the upper weight bound Y < 2^(1.22m+3), so the
    // subsequent states are below 2^95 even with all continuation bits odd.
    Row a{0, n, U(y), past, 0, 0, 0};
    int w = 0;
    for (int j = 0; j < 2 * m; ++j) {
        U p = y & 1;
        w += p;
        if (w + v < floor_at[j + 1])
            return;
        (j & 1 ? a.hi : a.lo) |= p << (j / 2);
        y = step(y);
    }
    if (w < tail)
        return;
    a.z = y;
    // v, and the three counts determining the complete two-bit histogram.
    a.key = ((v * 40 + pop(a.lo)) * 40 + pop(a.hi)) * 40 + pop(a.lo & a.hi);
    rows.push_back(a);
}

U equal(const Row &a, const Row &b) { return all_bits & ~((a.lo ^ b.lo) | (a.hi ^ b.hi)); }

// With common margins the nine intersections of these three indicator
// functions (first bit, second bit, both bits) determine the 4 by 4 table.
bool flat(U a, U b, U c, U d) {
    int k = pop(a & c);
    return k == pop(a & d) && k == pop(b & c) && k == pop(b & d);
}
bool same_table(const Row &a, const Row &b, const Row &c, const Row &d) {
    U l[] = {a.lo, a.hi, a.lo & a.hi}, r[] = {b.lo, b.hi, b.lo & b.hi};
    U s[] = {c.lo, c.hi, c.lo & c.hi}, t[] = {d.lo, d.hi, d.lo & d.hi};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (!flat(l[i], r[i], s[j], t[j]))
                return false;
    return true;
}
U choose(int common) { return m <= 20 ? common : common * (common - 1) / 2; }
U residue(const Row &a) { return (a.n % 6 * 6 + a.y % 6) * 6 + U(a.z % 6); }

void compare(const Side &l, const Side &r) {
    if (l.i == r.i || l.i == r.j || l.j == r.i || l.j == r.j)
        return;
    auto &x = hist[std::min(l.depth, r.depth)];
    x.disjoint += 8; // internal orders and exchange of the two sides
    const auto &a = rows[l.i], &b = rows[l.j], &c = rows[r.i], &d = rows[r.j];
    if (a.z == c.z || a.z == d.z || b.z == c.z || b.z == d.z)
        return;
    x.ends += 8;
    U ac = equal(a, c);
    int common = pop(l.eq & r.eq & ac);
    x.max_common = std::max(x.max_common, common);
    U tickets = 8 * choose(common);
    if (!tickets)
        return;
    x.live += 8;
    x.tickets += tickets;
    if (a.z != b.z && c.z != d.z)
        x.different += tickets;
    if (residue(a) == residue(b) && residue(a) == residue(c) && residue(a) == residue(d))
        x.mod6 += tickets;
    int k = pop(ac);
    if (k != pop(equal(a, d)) || k != pop(equal(b, c)) || k != pop(equal(b, d)))
        return;
    x.trace += tickets;
    if (!flat(a.lo, b.lo, c.lo, d.lo))
        return;
    x.binary += tickets;
    if (!same_table(a, b, c, d))
        return;
    x.full += tickets;
    x.grids += 8;
}

// Positive control for an empty full-table census. Four synthetic one-hot
// rows have the same margins and four identical cross tables.
void check_comparison() {
    m = 12;
    all_bits = (U(1) << m) - 1;
    for (int i = 0; i < 4; ++i)
        rows.push_back({U(7 + i / 2), U(i), 0, 0, U(1) << i, 0, 0});
    Side left{0, 1, 2, equal(rows[0], rows[1])};
    Side right{2, 3, 2, equal(rows[2], rows[3])};
    compare(left, right);
    rows[3].z = rows[0].z;
    compare(left, right);
    if (hist[2].disjoint != 16 || hist[2].ends != 8 || hist[2].full != 64 ||
        hist[2].grids != 8 || hist[2].different != 0)
        throw std::logic_error("synthetic comparison failed");
    rows.clear();
    hist[2] = {};
}

void measure() {
    U mask = (U(1) << base) - 1;
    std::sort(rows.begin(), rows.end(), [mask](const Row &a, const Row &b) {
        return a.key != b.key ? a.key < b.key : (a.past & mask) < (b.past & mask);
    });
    std::vector<Side> sides;
    for (int i = 0, end = int(rows.size()); i < end;) {
        int j = i;
        sides.clear();
        while (j < end && rows[i].key == rows[j].key) {
            int k = j;
            while (k < end && rows[k].key == rows[j].key &&
                   !((rows[k].past ^ rows[j].past) & mask)) {
                for (int h = j; h < k; ++h) {
                    U diff = rows[h].past ^ rows[k].past;
                    int d = diff ? __builtin_ctzll(diff) : 63;
                    if (d >= 69 * m / 100)
                        std::cout << "S," << m << ',' << std::min(rows[h].n, rows[k].n) << ','
                                  << std::max(rows[h].n, rows[k].n) << '\n';
                    hist[d].sides += 2;
                    if (rows[h].z == rows[k].z)
                        hist[d].merged += 2;
                    Side s{h, k, d, equal(rows[h], rows[k])};
                    for (const Side &prev : sides)
                        compare(s, prev);
                    sides.push_back(s);
                }
                ++k;
            }
            j = k;
        }
        i = j;
    }
    // The total number of ordered sides bounds every ticket counter,
    // including the orientation factor. Fail closed on unsupported sizes.
    Big total = 0;
    for (auto &a : hist)
        total += a.sides;
    if (total * total * choose(m) > std::numeric_limits<U>::max())
        throw std::overflow_error("ticket count requires wider storage");
    Counts s{};
    for (int i = 63; i >= base; --i) {
        const auto &a = hist[i];
        s.sides += a.sides;
        s.merged += a.merged;
        s.disjoint += a.disjoint;
        s.ends += a.ends;
        s.live += a.live;
        s.tickets += a.tickets;
        s.trace += a.trace;
        s.binary += a.binary;
        s.full += a.full;
        s.grids += a.grids;
        s.different += a.different;
        s.mod6 += a.mod6;
        s.max_common = std::max(s.max_common, a.max_common);
        if (i > m)
            continue;
        std::cout << m << ',' << i << ',' << eligible << ',' << rows.size() << ',' << s.sides
                  << ',' << s.merged << ',' << s.disjoint << ',' << s.ends << ',' << s.live
                  << ',' << s.tickets << ',' << s.trace << ',' << s.binary << ',' << s.full
                  << ',' << s.grids << ',' << s.different << ',' << s.mod6 << ','
                  << s.max_common << '\n';
    }
    std::cout.flush();
}
} // namespace

int main() {
    check_comparison();
    powers[0] = 1;
    for (int i = 1; i <= max_m; ++i)
        powers[i] = 3 * powers[i - 1];
    std::cout << "m,length,N,H,sides,merged,disjoint,ends,live,tickets,trace,binary,full,"
                 "grids,different,mod6,max_common\n";
    while (std::cin >> m >> tail >> base) {
        if (m < 10 || m > max_m || base < std::max(0, 9 * m / 10 - 12) || base > 69 * m / 100)
            return 1;
        for (int i = 1; i <= 2 * m; ++i)
            if (!(std::cin >> need[i] >> floor_at[i]))
                return 1;
        all_bits = (U(1) << m) - 1;
        prepare_chunks();
        eligible = 0;
        std::fill(hist, hist + 64, Counts{});
        rows.clear();
        visit(0, 0, 0, 0, 0);
        measure();
    }
}
