// Read one complete shell. The parity at the left edge is bit zero.
// Compute counts for every occupied leaf in both reveal orders.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
namespace {
using U = std::uint64_t;
using Counts = std::uint32_t;
using Word = std::uint32_t;
constexpr int limit = 26;
using Table = std::vector<U>;
void check(bool ok) {
    if (!ok)
        throw std::runtime_error("inconsistent split stream");
}
U read(std::istream &in) {
    U x;
    check(bool(in.read(reinterpret_cast<char *>(&x), 8)));
    return x;
}
struct Tag {
    int m, j, l;
    U N, B;
    int r() const { return (24 * l + 24) / 25; }
    int k() const { return (l + 24) / 25; }
    void print(std::ostream &o) const { o << m << ',' << j << ',' << l; }
};
struct Path {
    U all = 0, high = 0;
    void add(U n, U h) {
        all += n;
        high += h;
    }
};
struct Level {
    U occupied = 0, positive = 0, positive_rows = 0, plus_odd = 0, loo = 0, single = 0, peak = 0,
      parent_squares = 0, detail = 0;
    void record(U a, U b, bool mark) {
        U n = a + b;
        occupied += n > 0;
        single += n == 1;
        positive += mark;
        positive_rows += mark ? n : 0;
        plus_odd += mark ? b : 0;
        loo += a && 12 * b > 13 * (a - 1) ? a : 0;
        loo += b && 12 * (b - 1) > 13 * a ? b : 0;
        peak = std::max(peak, n);
        parent_squares += n * n;
        U diff = a > b ? a - b : b - a;
        detail += diff * diff;
    }
};
// Each 5-bit field stores a visit count. Add one at the visited parent,
// with a distinct leave-one-out decision for each of the two children.
std::vector<Counts> walk(const Tag &t, const std::vector<Word> &n, bool reverse,
                         std::ostream &out) {
    const Word size = 1u << t.l;
    // Internal nodes at depth d occupy [2^d,2^(d+1)). A child's new bit
    // is its top bit in a left reading, its low bit in a right reading.
    Table tree(size);
    auto last = [&](Word x) { return reverse ? 2 * x : x; };
    auto other = [&](Word x, Word w) { return reverse ? 2 * x + 1 : x + w; };
    for (Word w = size / 2; w; w >>= 1) {
        for (Word i = 0; i < w; ++i) {
            Word a = last(i), b = other(i, w);
            tree[w + i] = (2 * w == size) ? U(n[a]) + n[b] : tree[2 * w + a] + tree[2 * w + b];
        }
    }
    std::vector<Counts> paths(1);
    for (int d = 0; d < t.r(); ++d) {
        Word w = 1u << d;
        std::vector<Counts> next(2 * w);
        Level v;
        for (Word i = 0; i < w; ++i) {
            Word u = last(i), z = other(i, w);
            U a = 2 * w == size ? n[u] : tree[2 * w + u];
            U b = 2 * w == size ? n[z] : tree[2 * w + z];
            bool mark = 12 * b > 13 * a;
            v.record(a, b, mark);
            Counts val = paths[i] + mark * (1 + (d < 17 ? 32 : 0));
            val += (1u << 15) * (12 * b > 13 * a + 12) + (1u << 20) * (12 * b > 13 * a + 96);
            next[u] = val + 1024 * (a && 12 * b > 13 * (a - 1));
            next[z] = val + 1024 * (b && 12 * (b - 1) > 13 * a);
        }
        paths.swap(next);
        t.print(out);
        out << ',' << int(reverse) << ',' << d + 1 << ',' << v.occupied << ',' << v.positive << ','
            << v.positive_rows << ',' << v.plus_odd << ',' << v.loo << ',' << v.single << ','
            << v.peak << ',' << v.parent_squares << ',' << v.detail << '\n';
    }
    return paths;
}
// A greedy reading. At each node choose the unread position with the
// smallest odd count, then break ties by the original bit index. A mark
// certifies that *all* remaining bits pass on this one parent. No rows
// are removed in forming later parent populations.
struct Cell {
    Word n, h, flags;
};
struct Greedy {
    const Tag &t;
    std::vector<Cell> data;
    std::vector<Word> tmp;
    int index[limit]{};
    Path hist[3][limit + 1][2]{};
    explicit Greedy(const Tag &tag) : t(tag), data(1u << tag.l), tmp(1u << (tag.l - 1)) {
        for (int i = 0; i < t.l; ++i)
            index[i] = i;
    }
    void descend(Cell *start, int l, U n, int marks) {
        if (!n)
            return;
        if (l == t.l - t.r()) {
            for (int i = 0; i < (1 << l); ++i) {
                auto &c = start[i];
                for (int h = 0; h < 3; ++h)
                    hist[h][(marks >> (5 * h)) & 31][(c.flags >> h) & 1].add(c.n, c.h);
            }
            return;
        }
        // Marginalize one dimension at a time. The work over all dimensions
        // is less than twice the size of this subtable.
        int half = 1 << (l - 1);
        U best = 0;
        for (int x = 0; x < half; ++x) {
            best += start[x + half].n;
            tmp[x] = start[x].n + start[x + half].n;
        }
        int pos = l - 1;
        for (int j = l - 2; j >= 0; --j) {
            U sum = 0;
            int d = 1 << j;
            for (int x = 0; x < d; ++x) {
                sum += tmp[x + d];
                tmp[x] += tmp[x + d];
            }
            if (sum < best || (sum == best && index[j] < index[pos])) {
                pos = j;
                best = sum;
            }
        }
        // Split into consecutive subtables by moving pos to the top.
        if (pos != l - 1) {
            int d = 1 << pos;
            for (int a = 0; a < half; a += 2 * d)
                for (int x = 0; x < d; ++x)
                    std::swap(start[a + d + x], start[a + half + x]);
            std::swap(index[pos], index[l - 1]);
        }
        U even = n - best;
        marks += (12 * best > 13 * even) + 32 * (12 * best > 13 * even + 12) +
                 1024 * (12 * best > 13 * even + 96);
        descend(start, l - 1, even, marks);
        descend(start + half, l - 1, best, marks);
        if (pos != l - 1)
            std::swap(index[pos], index[l - 1]);
    }
    void report(std::ostream &o) {
        for (int h = 0; h < 3; ++h)
            for (int v = 0; v <= t.r(); ++v)
                for (int a = 0; a < 2; ++a) {
                    auto &z = hist[h][v][a];
                    if (z.all) {
                        t.print(o);
                        o << ',' << (h == 2 ? 8 : h) << ',' << v << ',' << a << ',' << z.all << ','
                          << z.high << '\n';
                    }
                }
    }
};
void count(const Tag &t, const std::vector<Word> &n, const std::vector<Word> &h,
           std::ostream &levels, std::ostream &joint, std::ostream &adaptive) {
    auto left = walk(t, n, false, levels), right = walk(t, n, true, levels);
    Greedy greedy(t);
    Path bins[3][limit + 1][limit + 1]{};
    U all = 0, high = 0;
    U common = 0, common_high = 0;
    for (Word i = 0; i < n.size(); ++i)
        if (n[i]) {
            check(n[i] >= h[i]);
            all += n[i];
            high += h[i];
            int f = left[i & (left.size() - 1)], r = right[i >> (t.l - t.r())];
            Word flags = 0;
            for (int d : {0, 3, 4})
                if (((f >> (5 * d)) & 31) >= t.k() && ((r >> (5 * d)) & 31) >= t.k())
                    flags |= 1u << (d == 0 ? 0 : d - 2);
            greedy.data[i] = {n[i], h[i], flags};
            bool keep = (f & 31) >= t.k() && (r & 31) >= t.k() && ((f >> 10) & 31) >= t.k() &&
                        ((r >> 10) & 31) >= t.k();
            if (keep) {
                common += n[i];
                common_high += h[i];
            }
            for (int u = 0; u < 3; ++u, f >>= 5, r >>= 5)
                bins[u][f & 31][r & 31].add(n[i], h[i]);
        }
    check(high == t.B && all <= t.N);
    greedy.descend(greedy.data.data(), t.l, all, 0);
    greedy.report(adaptive);
    for (int u = 0; u < 3; ++u)
        for (int i = 0; i <= t.r(); ++i)
            for (int j = 0; j <= t.r(); ++j) {
                auto &z = bins[u][i][j];
                if (z.all) {
                    t.print(joint);
                    joint << ',' << u << ',' << i << ',' << j << ',' << z.all << ',' << z.high
                          << '\n';
                }
            }
    t.print(std::cout);
    std::cout << ',' << all << ',' << common << ',' << common_high << '\n';
}
} // namespace
int main(int argc, char **argv) {
    if (argc != 3)
        return 1;
    std::ifstream f(argv[1], std::ios::binary);
    std::string base = argv[2];
    std::ofstream levels(base + "-levels.csv"), joint(base + "-joint.csv"),
        words(base + "-words.csv"), adaptive(base + "-adaptive.csv");
    int m = int(read(f));
    U N = read(f), B = read(f), Y = read(f), Z = read(f), windows = read(f);
    check(N <= UINT32_MAX && B <= N && m >= 13 && m <= 42);
    std::cout << m << ',' << N << ',' << B << ',' << Y << ',' << Z << '\n';
    for (int j = 0; j < 8 + 2 * int(windows); ++j) {
        Tag t{m, j, j < 8 ? m * (j + 1) / 4 - m * j / 4 : 26, N, B};
        std::vector<Word> n(1u << t.l), h(n.size());
        if (j < 8) {
            for (Word w = 0; w < n.size(); ++w) {
                n[w] = read(f);
                h[w] = read(f);
                words << m << ',' << j << ',' << w << ',' << n[w] << ',' << h[w] << '\n';
            }
        } else {
            std::vector<U> buffer(65536);
            for (Word w = 0; w < n.size(); w += buffer.size()) {
                check(bool(f.read(reinterpret_cast<char *>(buffer.data()), buffer.size() * 8)));
                for (Word x = 0; x < buffer.size(); ++x) {
                    n[w + x] = Word(buffer[x]);
                    h[w + x] = Word(buffer[x] >> 32);
                }
            }
        }
        count(t, n, h, levels, joint, adaptive);
    }
    check(f.peek() == std::char_traits<char>::eof() && levels && joint && words && adaptive);
}
