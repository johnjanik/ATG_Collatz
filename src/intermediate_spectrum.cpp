// Walsh census of the full agreement kernel for b=2, without pair iteration.
// The block index uses the parity word itself, a relabeling of its residue.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <omp.h>
#include <stdexcept>
#include <vector>

namespace {
using U = std::uint64_t;
using Big = unsigned __int128;
using I = std::int64_t;
std::ofstream local;
constexpr int batch = 2048;
constexpr int lines = batch / 64;
int m, need[81], threshold;
U three[41], inv[41];

struct Step {
    unsigned factor, add, odds, need, bits;
};
struct Table {
    int len, mask;
    std::vector<Step> data;
    void init(int start, int length) {
        len = length;
        mask = (1 << len) - 1;
        data.clear();
        for (int a = 0; a <= mask; ++a) {
            unsigned y = a, w = 0, bits = 0;
            int limit = 0;
            for (int t = 0; t < length; ++t) {
                unsigned bit = y & 1;
                bits |= bit << t;
                w += bit;
                y = bit ? (3 * y + 1) / 2 : y / 2;
                if (start >= 0)
                    limit = std::max(limit, need[start + t + 1] - int(w));
            }
            data.push_back({unsigned(three[w]), y, w, unsigned(limit), bits});
        }
    }
};
Table last, past[4], block[8];
std::vector<int> allowed[41];

// Swap the six pairs of row/column index bits of a 64 by 64 bit matrix.
static void transpose(U *x) {
    for (int stride = 1; stride < 64; stride *= 2) {
        U mask = ~U(0) / ((U(1) << stride) + 1);
        for (int base = 0; base < 64; base += 2 * stride) {
            for (int j = base; j < base + stride; ++j) {
                U t = ((x[j] >> stride) ^ x[j + stride]) & mask;
                x[j] ^= t << stride;
                x[j + stride] ^= t;
            }
        }
    }
}

struct Type {
    int letters, post, prior_bits;
};
struct Layout {
    std::vector<int> positions;
    std::vector<Type> types;
    void init(int j) {
        int a = 2 * m * j / 8, b = 2 * m * (j + 1) / 8;
        positions.clear();
        types.clear();
        std::vector<Type> signs;
        for (int i = 0; i < 2 * m; i += 2)
            if (i + 1 < a || i >= b) {
                positions.push_back(i);
                for (int r = 1; r <= 3; ++r)
                    signs.push_back({1, int(i >= b), i >= b ? 0 : __builtin_popcount(r)});
            }
        types = signs;
        for (int p = 0; p < int(signs.size()); ++p)
            for (int q = (p / 3 + 1) * 3; q < int(signs.size()); ++q)
                types.push_back({2, signs[p].post + signs[q].post,
                                 signs[p].prior_bits + signs[q].prior_bits});
    }
};
Layout layouts[8];

// Buffer bit columns for all rows of one matched block. The signs for
// each letter are its first bit, its second bit and their exclusive or.
struct Bucket {
    std::vector<Big> words;
    std::vector<unsigned> negative;
    U total = 0;
    void flush(const Layout &layout) {
        if (words.empty())
            return;
        if (negative.empty())
            negative.resize(layout.types.size());
        alignas(64) U columns[120][lines];
        int n = int(words.size());
        int width = (n + 63) / 64;
        for (int t = 0; t < width; ++t) {
            alignas(64) U bits[128]{};
            for (int i = 0; i < 64 && t * 64 + i < n; ++i) {
                Big w = words[t * 64 + i];
                bits[i] = U(w);
                bits[i + 64] = U(w >> 64);
            }
            transpose(bits);
            if (m > 32)
                transpose(bits + 64);
            int k = 0;
            for (int p : layout.positions) {
                columns[k++][t] = bits[p];
                columns[k++][t] = bits[p + 1];
                columns[k++][t] = bits[p] ^ bits[p + 1];
            }
        }
        int chars = 3 * int(layout.positions.size());
        for (int k = 0; k < chars; ++k) {
            unsigned count = 0;
#pragma omp simd reduction(+ : count)
            for (int t = 0; t < width; ++t)
                count += __builtin_popcountll(columns[k][t]);
            negative[k] += count;
        }
        int s = chars;
        for (int p = 0; p < chars; ++p) {
            for (int q = (p / 3 + 1) * 3; q < chars; ++q) {
                unsigned count = 0;
#pragma omp simd reduction(+ : count)
                for (int t = 0; t < width; ++t)
                    count += __builtin_popcountll(columns[p][t] ^ columns[q][t]);
                negative[s++] += count;
            }
        }
        if (s != int(negative.size()))
            throw std::logic_error("layout");
        total += n;
        words.clear();
    }
    void put(const Layout &layout, Big word) {
        words.push_back(word);
        if (words.size() == batch)
            flush(layout);
    }
};

struct Worker {
    std::vector<Bucket> bins[8];
    U N = 0, B = 0;
    void finish(Big x) {
        ++N;
        int weight = 0;
        Big word = 0;
        int index[8];
        for (int j = 0; j < 8; ++j) {
            int left = 2 * m * j / 8;
            auto &tab = block[j];
            const auto &step = tab.data[U(x) & tab.mask];
            index[j] = weight + 2 * m - left >= threshold ? int(step.bits) : -1;
            word |= Big(step.bits) << left;
            weight += step.odds;
            x = (x >> tab.len) * step.factor + step.add;
        }
        B += weight >= threshold;
        for (int j = 0; j < 8; ++j)
            if (index[j] >= 0)
                bins[j][index[j]].put(layouts[j], word);
    }
    void visit(int i, unsigned w, U y) {
        if (i < m - last.len) {
            for (int e = 0; e < 2; ++e) {
                if (int(w) + e < need[i + 1])
                    continue;
                U x = y + ((y & 1) ^ e) * three[w];
                visit(i + 1, w + e, e ? (3 * x + 1) / 2 : x / 2);
            }
            return;
        }
        for (int a : allowed[w]) {
            U q = (((a - y) * inv[w]) & last.mask) + (U(1) << last.len);
            const auto &s = last.data[a];
            Big x = ((y + Big(q) * three[w]) >> last.len) * s.factor + s.add;
            unsigned count = w + s.odds;
            bool ok = true;
            for (auto &tab : past) {
                const auto &step = tab.data[U(x) & tab.mask];
                if (count < step.need) {
                    ok = false;
                    break;
                }
                x = (x >> tab.len) * step.factor + step.add;
                count += step.odds;
            }
            if (ok && 5 * int(count) < 7 * m)
                finish(x);
        }
    }
};

struct Stat {
    long long count = 0;
    I sum = 0;
    Big squares = 0;
    void add(I value) {
        ++count;
        sum += value;
        squares += Big(value) * value;
    }
};
std::string digits(Big x) {
    if (x < 10)
        return std::to_string(unsigned(x));
    return digits(x / 10) + char('0' + x % 10);
}

void shell() {
    auto start = omp_get_wtime();
    int cut = m - 9;
    last.init(cut, m - cut);
    for (int i = 0; i < 4; ++i)
        past[i].init(m + m * i / 4, m * (i + 1) / 4 - m * i / 4);
    for (int j = 0; j < 8; ++j) {
        block[j].init(-1, 2 * m * (j + 1) / 8 - 2 * m * j / 8);
        layouts[j].init(j);
    }
    for (int v = 0; v <= cut; ++v) {
        allowed[v].clear();
        for (int a = 0; a <= last.mask; ++a)
            if (int(last.data[a].need) <= v)
                allowed[v].push_back(a);
    }
    int split = std::min(12, cut);
    Table first;
    first.init(0, split);
    int threads = std::min(2, omp_get_max_threads());
    std::vector<Worker> workers(threads);
    for (auto &w : workers)
        for (int j = 0; j < 8; ++j)
            w.bins[j].resize(block[j].mask + 1);
#pragma omp parallel num_threads(threads)
    {
        auto &w = workers[omp_get_thread_num()];
#pragma omp for schedule(dynamic) nowait
        for (int h = 0; h <= first.mask; ++h) {
            const auto &s = first.data[h];
            if (!s.need)
                w.visit(split, s.odds, s.add);
        }
        for (int j = 0; j < 8; ++j)
            for (auto &g : w.bins[j])
                g.flush(layouts[j]);
    }
    U N = 0, B = 0;
    for (auto &w : workers) {
        N += w.N;
        B += w.B;
    }
    if (N > std::numeric_limits<unsigned>::max())
        throw std::overflow_error("size");
    for (int j = 0; j < 8; ++j) {
        const auto &types = layouts[j].types;
        Stat totals[3][3][5]{};
        for (int k = 0; k <= block[j].mask; ++k) {
            Stat cell[3][3][5]{};
            U n = 0;
            std::vector<I> minus(types.size());
            for (auto &w : workers) {
                auto &g = w.bins[j][k];
                n += g.total;
                for (size_t i = 0; i < g.negative.size(); ++i)
                    minus[i] += g.negative[i];
            }
            totals[0][0][0].add(n);
            cell[0][0][0].add(n);
            for (size_t i = 0; i < types.size(); ++i) {
                auto a = types[i];
                totals[a.letters][a.post][a.prior_bits].add(I(n) - 2 * minus[i]);
                cell[a.letters][a.post][a.prior_bits].add(I(n) - 2 * minus[i]);
            }
            if (local.is_open())
                for (int r = 0; r <= 2; ++r)
                    for (int p = 0; p <= r; ++p)
                        for (int u = 0; u <= 4; ++u) {
                            auto z = cell[r][p][u];
                            if (z.count)
                                local << m << ',' << j << ',' << k << ',' << r << ',' << p << ','
                                      << u << ',' << z.count << ',' << z.sum << ',' << digits(z.squares)
                                      << '\n';
                        }
        }
        for (int r = 0; r <= 2; ++r)
            for (int p = 0; p <= r; ++p)
                for (int u = 0; u <= 4; ++u) {
                    auto z = totals[r][p][u];
                    if (z.count)
                        std::cout << m << ',' << j << ',' << N << ',' << B << ',' << r << ',' << p
                                  << ',' << u << ',' << z.count << ',' << z.sum << ','
                                  << digits(z.squares) << '\n';
                }
    }
    std::cout.flush();
    if (local.is_open())
        local.flush();
    std::cerr << "Walsh m=" << m << " N=" << N << " B=" << B
              << " time=" << omp_get_wtime() - start << "s\n";
}
} // namespace

int main(int argc, char **argv) {
    if (argc == 2) {
        local.exceptions(std::ofstream::failbit | std::ofstream::badbit);
        local.open(argv[1]);
        local << "m,block,word,letters,post,prior_bits,terms,sum,squares\n";
    } else if (argc != 1)
        return 1;
    three[0] = 1;
    for (int i = 0; i <= 40; ++i) {
        if (i)
            three[i] = three[i - 1] * 3;
        inv[i] = 1;
        for (int h = 0; h < 6; ++h)
            inv[i] *= 2 - inv[i] * three[i];
    }
    std::cout << "m,block,N,B,letters,post,prior_bits,terms,sum,squares\n";
    while (std::cin >> m >> threshold) {
        if (m < 21 || m > 40)
            return 1;
        for (int i = 1; i <= 2 * m; ++i)
            if (!(std::cin >> need[i]))
                return 1;
        shell();
    }
}
