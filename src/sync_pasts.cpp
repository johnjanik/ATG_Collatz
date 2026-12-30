// Synchronized reverse cuts on the exact ambient rows from entrance_pasts.cpp.
// Input is the archive m,v,x,z,a,b,rank,trits. No inverse history from the
// archive is used. Alternatives for an entrance are sets, not multisets.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using U = std::uint64_t;
using Wide = unsigned __int128;
using Ends = std::vector<int>;
using Ticket = std::array<int, 4>;

std::string decimal(Wide x) {
    std::string s;
    do {
        s.push_back('0' + x % 10);
    } while ((x /= 10));
    return {s.rbegin(), s.rend()};
}
Wide fall4(U n) { return n < 4 ? 0 : Wide(n) * (n - 1) * (n - 2) * (n - 3); }

// Positions in left and right refer to distinct rows, even for repeated ends.
// When both sides have the same suffix they use the same vector of rows.
U peel(const Ends &left, const Ends &right, bool same) {
    if (left.size() < 3 || right.size() < 3 || (same && left.size() < 5))
        return 0;
    bool clean = true;
    for (int i = 0; i < (int)left.size(); ++i)
        for (int j = 0; j < (int)right.size(); ++j)
            if ((!same || i != j) && left[i] == right[j])
                clean = false;
    if (clean) {
        if (same)
            return fall4(left.size());
        return U(left.size()) * (left.size() - 1) * right.size() * (right.size() - 1);
    }
    std::vector<Ticket> rows;
    for (int i = 0; i < (int)left.size(); ++i)
        for (int j = 0; j < (int)left.size(); ++j)
            if (i != j)
                for (int k = 0; k < (int)right.size(); ++k)
                    for (int l = 0; l < (int)right.size(); ++l)
                        if (k != l && left[i] != right[k] && left[j] != right[k] &&
                            left[i] != right[l] && left[j] != right[l])
                            rows.push_back({i, j, k, l});
    for (;;) {
        auto old = rows.size();
        for (int c = 0; c < 4; ++c) {
            std::map<Ticket, int> degree;
            for (auto x : rows) {
                x[c] = -1;
                ++degree[x];
            }
            rows.erase(std::remove_if(rows.begin(), rows.end(),
                                      [&](Ticket x) {
                                          x[c] = -1;
                                          return degree.at(x) < 2;
                                      }),
                       rows.end());
        }
        if (rows.size() == old)
            return old;
    }
}

struct Row {
    U x, z;
    unsigned first, second, suffix;
    int end;
    int letter(int i) const { return ((first >> i) & 1) + 2 * ((second >> i) & 1); }
    std::vector<std::array<int, 4>> paths;
};

struct Totals {
    U labels = 0, mass = 0, active = 0, largest = 0, max_group = 0;
    Wide numerator = 0, tickets = 0, core = 0, max_core = 0;
    void print(int m, int v, int mod, const char *kind) const {
        std::cout << m << ',' << v << ',' << mod << ',' << kind << ',' << labels << ',' << mass
                  << ',' << largest << ',' << decimal(numerator) << ',' << decimal(tickets) << ','
                  << active << ',' << max_group << ',' << decimal(core) << ',' << decimal(max_core)
                  << '\n';
    }
};

struct Cell {
    int m, v, t, c, a, need[32]{};
    std::vector<Row> rows;
    Cell(int m, int v) : m(m), v(v), t(2 * m - 69 * m / 100), c(t / 2), a(t / 4) {
        U pow3 = 1;
        for (int i = 1; i <= t; ++i) {
            need[i] = need[i - 1];
            if (pow3 < (U(1) << i)) {
                ++need[i];
                pow3 *= 3;
            }
        }
    }
    void invert(Row &row, U x, int i, int w, int wc = 0, int rc = 0) {
        // A multiple of three could never pass the next unit check or
        // undo the first remaining odd step, since even inverses preserve it.
        if (w < need[i] || w > i || x % 3 == 0)
            return;
        if (i == c) {
            wc = w;
            rc = x % 36;
        }
        if (i == a) {
            row.paths.push_back({wc, rc, w, int(x % 36)});
            return;
        }
        invert(row, 2 * x, i - 1, w, wc, rc);
        if (x % 3 == 2)
            invert(row, (2 * x - 1) / 3, i - 1, w - 1, wc, rc);
    }

    void add(U x, U z, unsigned p, unsigned q) {
        Row row{x, z, p, q, unsigned(x % (1u << (69 * m / 100))), 0, {}};
        invert(row, x, t, need[t]);
        if (!row.paths.empty())
            rows.push_back(std::move(row));
    }
    using Block = std::vector<int>;
    using Lists = std::map<int, Block>;
    void count(const Lists &lists, int mod, const char *kind) const {
        Totals res;
        const int colors = m <= 20 ? 4 : 16;
        std::vector<int> freq(colors * rows.size());
        std::unordered_map<U, int> parallel;
        for (const auto &entry : lists) {
            const auto &block = entry.second;
            ++res.labels;
            res.mass += block.size();
            res.largest = std::max<U>(res.largest, block.size());
            res.numerator += fall4(block.size());
            if (block.size() < 4)
                continue;
            // The rows are in suffix order. Singletons cannot form a side.
            std::vector<std::pair<int, int>> spans;
            for (int i = 0, j; i < (int)block.size(); i = j) {
                for (j = i + 1;
                     j < (int)block.size() && rows[block[i]].suffix == rows[block[j]].suffix; ++j) {
                }
                if (j > i + 1)
                    spans.emplace_back(i, j);
            }
            if (spans.empty())
                continue;
            Wide before = res.tickets;
            std::array<Ends, 16> buf;
            std::array<std::vector<Ends>, 16> big;
            std::vector<int> reset;
            for (int i = 0; i < m; ++i)
                for (int j = (m <= 20 ? m : i + 1); j < (m <= 20 ? m + 1 : m); ++j) {
                    std::array<int, 16> sides{};
                    parallel.clear();
                    reset.clear();
                    for (int color = 0; color < colors; ++color)
                        big[color].clear();
                    for (auto [begin, end] : spans) {
                        unsigned mask = 0;
                        for (int r = begin; r < end; ++r) {
                            auto &x = rows[block[r]];
                            int s = x.letter(i) + (j == m ? 0 : 4 * x.letter(j));
                            mask |= 1u << s;
                            buf[s].push_back(x.end);
                        }
                        while (mask) {
                            int s = __builtin_ctz(mask);
                            mask &= mask - 1;
                            auto &g = buf[s];
                            res.max_group = std::max<U>(res.max_group, g.size());
                            for (int r = 1; r < (int)g.size(); ++r)
                                for (int q = 0; q < r; ++q) {
                                    int x = std::min(g[r], g[q]) * colors + s;
                                    int y = std::max(g[r], g[q]) * colors + s;
                                    int hit = freq[x]++;
                                    reset.push_back(x);
                                    if (x != y) {
                                        hit += freq[y]++;
                                        reset.push_back(y);
                                        hit -= parallel[(U(x) << 32) | y]++;
                                    }
                                    if (hit > sides[s])
                                        throw std::logic_error("terminal incidences");
                                    res.tickets += 8 * (sides[s]++ - hit);
                                }
                            if (g.size() >= 3)
                                big[s].push_back(g);
                            g.clear();
                        }
                    }
                    for (auto r : reset)
                        freq[r] = 0;
                    for (int s = 0; s < colors; ++s) {
                        const auto &groups = big[s];
                        for (int left = 0; left < (int)groups.size(); ++left)
                            for (int right = 0; right <= left; ++right) {
                                U kept = peel(groups[left], groups[right], left == right);
                                res.core += (left == right ? 1 : 2) * kept;
                                res.max_core = std::max<Wide>(res.max_core, kept);
                            }
                    }
                }
            res.active += res.tickets > before;
        }
        res.print(m, v, mod, kind);
    }
    void analyze(std::ofstream &trace) {
        std::sort(rows.begin(), rows.end(), [](const Row &x, const Row &y) {
            return x.suffix == y.suffix ? x.x < y.x : x.suffix < y.suffix;
        });
        std::map<U, int> keys;
        Lists base;
        for (int i = 0; i < (int)rows.size(); ++i) {
            Row &r = rows[i];
            r.end = keys.emplace(r.z, keys.size()).first->second;
            base[0].push_back(i);
            if (trace.is_open())
                for (auto h : r.paths)
                    trace << m << ',' << v << ',' << r.x << ',' << r.z << ',' << r.first << ','
                          << r.second << ',' << h[0] << ',' << h[1] << ',' << h[2] << ',' << h[3]
                          << '\n';
        }
        count(base, 0, "D");
        for (int M : {1, 2, 3, 6, 36}) {
            Lists common, product, later, earlier;
            for (int i = 0; i < (int)rows.size(); ++i) {
                std::set<int> al, cl, both;
                for (auto [wc, rc, wa, ra] : rows[i].paths) {
                    int x = 36 * wc + rc % M, y = 36 * wa + ra % M;
                    cl.insert(x);
                    al.insert(y);
                    both.insert(x * 2048 + y);
                }
                for (int label : both)
                    common[label].push_back(i);
                for (int x : cl) {
                    if (M == 6)
                        later[x].push_back(i);
                    for (int y : al)
                        product[x * 2048 + y].push_back(i);
                }
                if (M == 6)
                    for (int y : al)
                        earlier[y].push_back(i);
            }
            count(common, M, "joint");
            count(product, M, "product");
            if (M == 6) {
                count(later, M, "c");
                count(earlier, M, "a");
            }
        }
    }
};
} // namespace

int main(int argc, char **argv) {
    std::ofstream trace;
    if (argc > 1) {
        trace.exceptions(std::ios::badbit | std::ios::failbit);
        trace.open(argv[1]);
        trace << "m,v,x,z,first,second,wc,rc,wa,ra\n";
    }
    std::map<std::pair<int, int>, Cell> strata;
    std::string line;
    std::getline(std::cin, line);
    if (line != "m,v,x,z,a,b,rank,trits")
        return 1;
    int m, v, rank, trits;
    U x, z;
    unsigned p, q;
    char sep;
    while (std::cin >> m >> sep >> v >> sep >> x >> sep >> z >> sep >> p >> sep >> q >> sep >>
           rank >> sep >> trits) {
        if (m < 18)
            continue;
        if (m > 23)
            return 1;
        strata.try_emplace({m, v}, m, v).first->second.add(x, z, p, q);
    }
    if (!std::cin.eof())
        return 1;
    std::cout << "m,v,M,kind,labels,incidences,largest_label,falling,tickets,live_labels,max_group,"
                 "core,biggest_core\n";
    for (auto &entry : strata) {
        entry.second.analyze(trace);
        std::cout.flush();
    }
}
