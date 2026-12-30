// Enumerate the *ambient* integers at the entrance before testing their pasts.
// Endpoints of edges below are terminal integers, not trajectory indices.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using U = std::uint64_t;
using Wide = unsigned __int128;
constexpr int levels = 32;
using Column = std::array<Wide, levels>;
int m, d, t, u, tail, need[48], floor_at[48];
U Q;
std::ofstream archive;
std::string decimal(Wide n) {
    std::string s;
    do {
        s.push_back(char('0' + n % 10));
        n /= 10;
    } while (n);
    return {s.rbegin(), s.rend()};
}
U step(U x) { return (x & 1) ? (3 * x + 1) / 2 : x / 2; }
int pop(unsigned x) { return __builtin_popcount(x); }

struct Past {
    int depth = 0;
    U multiplicity = 0, unrestricted = 0;
    unsigned trits = 0;
    // i steps and w odd inputs still to be supplied by the earlier prefix.
    void search(U x, int i, int w) {
        if (w < need[i] || w > i)
            return;
        depth = std::max(depth, u - w);
        if (i == 1)
            trits |= 1u << ((2 * x - 1) % 3);
        if (!i) {
            ++unrestricted;
            multiplicity += (Q <= x && x < 2 * Q);
            return;
        }
        search(2 * x, i - 1, w);
        if (x % 3 == 2)
            search((2 * x - 1) / 3, i - 1, w - 1);
    }
};

struct Row {
    U x, z;
    unsigned suffix, a, b, histogram;
    int rank, end;
    int letter(int k) const { return ((a >> k) & 1) + 2 * ((b >> k) & 1); }
};
struct Edge {
    int a, b, label;
};
struct Stratum {
    std::vector<Row> rows;
    Column size{}, pairs{}, tickets{}, full{}, same_hist{}, incident{}, tables{};
    std::array<Column, 5> occupied{};
    U starts = 0, outside = 0, multiple = 0, max_mult = 0;

    void add(int v, U x, U z, unsigned a, unsigned b) {
        Past p;
        p.search(x, t, u);
        starts += p.multiplicity;
        outside += p.unrestricted - p.multiplicity;
        multiple += p.multiplicity > 1;
        max_mult = std::max(max_mult, p.multiplicity);
        int rank = p.multiplicity ? u + 1 : p.depth;
        if (archive.is_open() && u == need[t])
            archive << m << ',' << v << ',' << x << ',' << z << ',' << a << ',' << b << ',' << rank
                    << ',' << p.trits << '\n';
        unsigned key = (pop(a) * 32 + pop(b)) * 32 + pop(a & b);
        rows.push_back({x, z, unsigned(x % (1 << d)), a, b, key, rank, 0});
        for (int h = 0; h <= rank; ++h)
            ++size[h];
    }

    void selected() {
        std::sort(rows.begin(), rows.end(), [](auto &x, auto &y) { return x.z < y.z; });
        int ends = 0;
        std::vector<int> freq(1, 0);
        for (int i = 0; i < int(rows.size()); ++i) {
            if (!i || rows[i].z != rows[i - 1].z) {
                ++ends;
                freq.push_back(0);
            }
            ++freq[ends];
            rows[i].end = ends;
        }
        std::sort(rows.begin(), rows.end(), [](auto &x, auto &y) { return x.suffix < y.suffix; });
        const int colors = m <= 20 ? 4 : 16;
        std::vector<U> deg((ends + 1) * colors);
        std::vector<int> next(rows.size());
        std::vector<Edge> edges[levels];
        std::unordered_map<U, U> both;
        for (int i = 0; i < m; ++i) {
            // j = m is the sentinel for a single selected letter.
            int first = m <= 20 ? m : i + 1;
            int stop = m <= 20 ? m + 1 : m;
            for (int j = first; j < stop; ++j) {
                for (auto &list : edges)
                    list.clear();
                std::array<int, 16> head{};
                for (int r = 0; r < int(rows.size()); ++r) {
                    auto &x = rows[r];
                    if (!r || rows[r - 1].suffix != x.suffix)
                        head.fill(-1);
                    int color = x.letter(i) + (j == m ? 0 : 4 * x.letter(j));
                    for (int k = head[color]; k != -1; k = next[k]) {
                        auto &y = rows[k];
                        edges[std::min(x.rank, y.rank)].push_back(
                            {std::min(x.end, y.end), std::max(x.end, y.end), color});
                    }
                    next[r] = head[color];
                    head[color] = r;
                }
                // Insert sides in decreasing attainable reverse depth. Each
                // newly compatible pair of unordered sides has 8 orderings.
                both.clear();
                std::fill(deg.begin(), deg.end(), 0);
                U total[16]{};
                Wide grids = 0, sides = 0, all = 0;
                for (int h = u + 1; h >= 0; --h) {
                    for (auto [a, b, c] : edges[h]) {
                        U overlap = deg[a * colors + c]++;
                        if (a != b) {
                            overlap += deg[b * colors + c]++;
                            if (freq[a] > 1 || freq[b] > 1)
                                overlap -= both[(U(a) * (ends + 1) + b) * colors + c]++;
                        }
                        if (overlap > total[c])
                            throw std::logic_error("invalid terminal incidence");
                        grids += Wide(8) * (total[c] - overlap);
                        all += Wide(8) * total[c]++;
                        sides += 2;
                    }
                    pairs[h] += sides;
                    tickets[h] += grids;
                    incident[h] += all - grids;
                }
            }
        }
    }

    static bool common_table(const Row &x, const Row &y, const Row &z, const Row &w) {
        auto features = [](const Row &r) { return std::array<unsigned, 3>{r.a, r.b, r.a & r.b}; };
        auto a = features(x), b = features(y), c = features(z), e = features(w);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                int k = pop(a[i] & c[j]);
                if (k != pop(a[i] & e[j]) || k != pop(b[i] & c[j]) || k != pop(b[i] & e[j]))
                    return false;
            }
        return true;
    }

    void stricter(int weight_v = 0) {
        bool higher = weight_v != 0;
        std::sort(rows.begin(), rows.end(), [](auto &x, auto &y) {
            return x.histogram == y.histogram ? x.suffix < y.suffix : x.histogram < y.histogram;
        });
        struct Pair {
            int i, j;
            unsigned eq;
        };
        std::vector<Pair> prev;
        for (int i = 0; i < int(rows.size()); ++i) {
            const auto &x = rows[i];
            // Equality of the four oriented tables fixes histograms within
            // each side. Compare across different side histograms as well.
            // The exploratory scan specifically requires a shared histogram.
            if (higher && i && x.histogram != rows[i - 1].histogram)
                prev.clear();
            for (int j = i - 1;
                 j >= 0 && rows[j].histogram == x.histogram && rows[j].suffix == x.suffix; --j) {
                const auto &y = rows[j];
                unsigned eq = ((1u << m) - 1) & ~((x.a ^ y.a) | (x.b ^ y.b));
                if (pop(eq) < (m + 19) / 20)
                    continue;
                for (auto [l, r, mask] : prev) {
                    const auto &z = rows[l], &w = rows[r];
                    if (x.z == z.z || x.z == w.z || y.z == z.z || y.z == w.z)
                        continue;
                    int k = pop(eq & mask & ~((x.a ^ z.a) | (x.b ^ z.b)));
                    int b = m <= 20 ? k : k * (k - 1) / 2;
                    if (!b)
                        continue;
                    int rank = std::min({x.rank, y.rank, z.rank, w.rank});
                    bool equal = x.histogram == z.histogram;
                    if (equal)
                        same_hist[rank] += 8 * b;
                    if (common_table(x, y, z, w)) {
                        tables[rank] += 8 * b;
                        if (equal)
                            full[rank] += 8 * b;
                        if (higher) {
                            if (archive.is_open()) {
                                auto a = std::minmax(x.x, y.x), c = std::minmax(z.x, w.x);
                                auto &p = a < c ? a : c, &q = a < c ? c : a;
                                archive << m << ',' << u << ',' << weight_v << ',' << 8 * b << ','
                                        << p.first << ',' << p.second << ',' << q.first << ','
                                        << q.second << '\n';
                            }
                            for (int h = 0; h <= u + 1; ++h) {
                                int n =
                                    (x.rank >= h) + (y.rank >= h) + (z.rank >= h) + (w.rank >= h);
                                occupied[n][h] += 8 * b;
                            }
                        }
                    }
                }
                prev.push_back({i, j, eq});
            }
        }
        for (int j = u; j >= 0; --j) {
            full[j] += full[j + 1];
            same_hist[j] += same_hist[j + 1];
            tables[j] += tables[j + 1];
        }
    }

    void report(int v, bool higher) {
        if (higher) {
            stricter(v);
            for (int h = 0; h <= u + 1; ++h) {
                std::cout << m << ',' << t << ',' << u << ',' << v << ',' << h << ','
                          << decimal(size[h]) << ',' << decimal(same_hist[h]) << ','
                          << decimal(full[h]);
                for (auto &col : occupied)
                    std::cout << ',' << decimal(col[h]);
                std::cout << '\n';
            }
            std::cout.flush();
            return;
        }
        selected();
        stricter();
        for (int h = 0; h <= u + 1; ++h)
            std::cout << m << ',' << t << ',' << u << ',' << v << ',' << h << ','
                      << decimal(size[h]) << ',' << decimal(pairs[h]) << ',' << decimal(tickets[h])
                      << ',' << decimal(same_hist[h]) << ',' << decimal(full[h]) << ','
                      << decimal(incident[h]) << ',' << starts << ',' << outside << ',' << multiple
                      << ',' << max_mult << ',' << decimal(tables[h]) << '\n';
        std::cout.flush();
    }
};

void control() {
    // Four one-hot words on disjoint supports. Replace the last two
    // by two-hot words to separate the two meanings of table equality.
    m = 12;
    u = 1;
    for (int test = 0; test < 3; ++test) {
        Stratum cell;
        for (unsigned i = 0; i < 4; ++i) {
            unsigned extra = (test == 1 && i >= 2) ? 1u << (i + 2) : 0;
            unsigned z = test == 2 ? 1 : 1 + i / 2;
            cell.rows.push_back({1 + 256 * i + i / 2, z, 1 + i / 2, (1u << i) | extra, 0,
                                 extra ? 2048u : 1024u, 2, 0});
        }
        cell.selected();
        cell.stricter();
        Wide count = test == 0 ? 64 : test == 1 ? 48 : 0;
        if (cell.tickets[2] != count || cell.tables[2] != count ||
            cell.same_hist[2] != (test == 0 ? 64 : 0) || cell.full[2] != cell.same_hist[2])
            throw std::logic_error("synthetic table or terminal test failed");
    }
}

void run(int weight = 0) {
    d = 69 * m / 100;
    t = 2 * m - d;
    u = weight ? weight : need[t];
    if (u < need[t] || u > t)
        throw std::logic_error("bad entrance weight");
    Q = U(1) << m;
    U factor = 1;
    for (int i = 0; i < u; ++i)
        factor *= 3;
    // Endpoints use the full real-error envelope, with integer rounding.
    U lo = (Wide(factor) * Q + (U(1) << t) - 1) >> t;
    U hi = (Wide(factor / 3) * (6 * Q - 3 + u)) >> t;
    std::array<Stratum, levels + 1> cells;
    for (U x = lo; x <= hi; ++x) {
        int v = u;
        U y = x;
        bool pass = true;
        for (int i = t + 1; i <= 2 * m; ++i) {
            v += y & 1;
            if (v < need[i] || 5 * v >= 7 * m) {
                pass = false;
                break;
            }
            y = step(y);
        }
        if (!pass)
            continue;
        unsigned a = 0, b = 0;
        int w = 0;
        for (int i = 0; i < 2 * m; ++i) {
            unsigned p = y & 1;
            w += p;
            if (v + w < floor_at[i + 1]) {
                pass = false;
                break;
            }
            (i & 1 ? b : a) |= p << (i / 2);
            y = step(y);
        }
        if (pass && w >= tail)
            cells.at(v).add(v, x, y, a, b);
    }
    for (int v = need[2 * m]; 5 * v < 7 * m; ++v)
        cells.at(v).report(v, weight != 0);
}
} // namespace

int main(int argc, char **argv) {
    control();
    bool higher = argc >= 2 && std::string(argv[1]) == "--higher";
    if (higher) {
        if (argc == 3) {
            archive.exceptions(std::ios::badbit | std::ios::failbit);
            archive.open(argv[2]);
            archive << "m,u,v,tickets,x1,x2,x3,x4\n";
        }
        std::cout << "m,t,u,v,h,entrances,histogram,full,k0,k1,k2,k3,k4\n";
    } else if (argc == 2) {
        archive.exceptions(std::ios::badbit | std::ios::failbit);
        archive.open(argv[1]);
        archive << "m,v,x,z,a,b,rank,trits\n";
    }
    if (!higher)
        std::cout << "m,t,u,v,h,entrances,sides,tickets,histogram,full,blocked,starts,"
                     "outside,multiple,max_mult,tables\n";
    while (std::cin >> m >> tail) {
        if (m < 12 || m > 23)
            return 1;
        for (int i = 1; i <= 2 * m; ++i)
            if (!(std::cin >> need[i] >> floor_at[i]))
                return 1;
        if (higher) {
            int weight;
            if (m > 18 || !(std::cin >> weight) || weight > 18)
                return 1;
            run(weight);
        } else {
            run();
        }
    }
}
