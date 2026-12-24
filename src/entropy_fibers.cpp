// Exact multiplicities at all dyadic depths H..m, using additive inverse
// parity addresses modulo 2^(2m). Process one group of low H bits at a time.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U = std::uint64_t;
using I = std::uint32_t;
using Wide = unsigned __int128;

struct Sweep {
    struct Rotation {
        Wide add;
        const std::vector<Wide> *prefix;
        std::size_t cursor;
        std::size_t remaining;
    };
    const int m, k, n, H, g, r, l;
    const Wide circle, mask;
    std::vector<int> need;
    std::vector<Wide> inv3;
    std::vector<std::vector<Wide>> prefix;
    std::vector<Rotation> rotations;
    std::vector<I> reverse, keys, temp;
    std::vector<std::vector<U>> hist;
    U starts = 0, unique = 0, carries = 0;
    static constexpr unsigned half = 13, bins = 1 << half;
    I low[bins] = {}, high[bins] = {};

    Sweep(int m, int k, int n, int H, int g)
        : m(m), k(k), n(n), H(H), g(g), r(m - H), l(H - g), circle(Wide(1) << (m + H)),
          mask(circle - 1), need(m + 1), inv3(m + 1, 1), prefix(k + 1), reverse(1u << r),
          hist(r + 1) {
        U z = 1;
        for (int i = 1; i <= m; ++i) {
            if (z < (U(1) << i)) {
                z *= 3;
                need[i] = need[i - 1] + 1;
            } else
                need[i] = need[i - 1];
        }
        // For unsigned arithmetic, 3 * (2*(2^128-1)/3+1) = 1 mod 2^128.
        Wide third = (~Wide(0)) / 3 * 2 + 1;
        if (3 * third != 1)
            throw std::logic_error("inverse of 3");
        for (int i = 1; i <= m; ++i)
            inv3[i] = inv3[i - 1] * third;
        for (I i = 1; i < reverse.size(); ++i)
            reverse[i] = (reverse[i >> 1] >> 1) | ((i & 1) << (r - 1));
        for (int d = 0; d <= r; ++d)
            hist[d].resize((1u << (r - d)) + 1);
    }

    // The initial weight for a suffix is fixed by its number of ones.
    void words(int i, int v, Wide a, int before) {
        if (v < need[i] || v > k || k - v > m - i)
            return;
        if (before < 0 && i == n) {
            prefix[v].push_back(a);
            return;
        }
        if (i == m) {
            const auto &p = prefix[before];
            if (p.empty())
                return;
            Wide start = (-a) & mask;
            auto it = std::lower_bound(p.begin(), p.end(), start, [&](Wide elem, Wide val) {
                return (elem & mask) < val;
            });
            rotations.push_back(
                {a, &p, it == p.end() ? 0 : std::size_t(it - p.begin()), p.size()});
            return;
        }
        words(i + 1, v, a, before);
        if (v < k) {
            words(i + 1, v + 1, a - (inv3[v + 1] << i), before);
        }
    }

    void collect(Wide end) {
        keys.clear();
        for (auto &rot : rotations) {
            const auto &p = *rot.prefix;
            std::size_t j = rot.cursor;
            while (rot.remaining) {
                Wide a = p[j];
                Wide sum = a + rot.add;
                if ((sum & mask) >= end)
                    break;
                // Retain the carry from the low m bits before extracting the address.
                U addr = U(sum >> m);
                I key = ((addr & ((1u << l) - 1)) << r) |
                        reverse[(addr >> H) & ((1u << r) - 1)];
                keys.push_back(key);
                ++low[key & (bins - 1)];
                ++high[key >> half];
                carries += ((U(sum) ^ U(a) ^ U(rot.add)) >> m) & 1;
                if (++j == p.size())
                    j = 0;
                --rot.remaining;
            }
            rot.cursor = j;
        }
        starts += keys.size();
    }
    void sort_bucket() {
        if (keys.size() >= U(1) << 32)
            throw std::overflow_error("Bucket size");
        if (keys.size() < bins) {
            std::sort(keys.begin(), keys.end());
        } else {
            temp.resize(keys.size());
            I u = 0, v = 0;
            for (I i = 0; i < bins; ++i) {
                I a = low[i], b = high[i];
                low[i] = u;
                high[i] = v;
                u += a;
                v += b;
            }
            for (I key : keys)
                temp[low[key & (bins - 1)]++] = key;
            for (I key : temp)
                keys[high[key >> half]++] = key;
        }
        std::fill_n(low, bins, 0);
        std::fill_n(high, bins, 0);
    }
    // In sorted order consecutive keys share a depth-d class if they
    // share the l low-address bits and d subsequent reversed bits.
    void count_bucket() {
        struct Node {
            int depth;
            I left;
        };
        Node stack[24] = {{-1, 0}};
        int top = 0;
        I rank = 0;
        auto boundary = [&](int depth) {
            I left = rank - 1;
            while (stack[top].depth > depth) {
                auto [d, start] = stack[top--];
                left = start;
                I size = rank - start;
                for (; d > std::max(depth, stack[top].depth); --d)
                    ++hist[d][size];
            }
            if (stack[top].depth < depth)
                stack[++top] = {depth, left};
        };
        I last = 0;
        for (I key : keys) {
            if (rank) {
                I diff = key ^ last;
                if (!diff)
                    continue;
                int depth = std::max(-1, r - 32 + __builtin_clz(diff));
                boundary(depth);
            }
            last = key;
            ++rank;
        }
        if (rank)
            boundary(-1);
        unique += rank;
    }

    int witness_depth = -1;
    std::ofstream witnesses;

    // Return to the original sorted circular lists only for the rare classes
    // containing at least nine distinct addresses. Retrieve every start there.
    void recover(U target, I size) {
        U q = U(1) << m;
        for (auto &rot : rotations) {
            const auto &p = *rot.prefix;
            Wide start = ((Wide(target) << m) - rot.add) & mask;
            auto it = std::lower_bound(p.begin(), p.end(), start, [&](Wide elem, Wide val) {
                return (elem & mask) < val;
            });
            auto scan = [&](auto from, Wide stop) {
                for (auto j = from; j != p.end() && (*j & mask) < stop; ++j) {
                    Wide sum = *j + rot.add;
                    if (((sum >> m) & ((U(1) << witness_depth) - 1)) == target)
                        witnesses << m << "," << k << "," << witness_depth << "," << target
                                  << "," << size << "," << (U(sum) & (q - 1)) << "\n";
                }
            };
            scan(it, start + q);
            if (start + q > circle)
                scan(p.begin(), start + q - circle);
        }
    }
    void find_classes(I bucket) {
        int drop = m - witness_depth;
        for (auto i = keys.begin(); i != keys.end();) {
            auto first = i;
            I count = 0;
            do {
                ++count;
                I z = *i;
                do {
                    ++i;
                } while (i != keys.end() && *i == z);
            } while (i != keys.end() && (*i >> drop) == (*first >> drop));
            if (count >= 9) {
                U addr = (U(bucket) << l) | (*first >> r) |
                         (U(reverse[*first & ((1u << r) - 1)]) << H);
                recover(addr & ((U(1) << witness_depth) - 1), count);
            }
        }
    }
    void run() {
        words(0, 0, 0, -1);
        for (int v = 0; v <= k; ++v) {
            auto &p = prefix[v];
            if (p.empty())
                continue;
            std::sort(p.begin(), p.end(),
                      [&](Wide x, Wide y) { return (x & mask) < (y & mask); });
            words(n, v, 0, v);
        }
        for (I b = 1; b <= (1u << g); ++b) {
            collect(Wide(b) << (m + l));
            sort_bucket();
            count_bucket();
            if (witness_depth >= 0)
                find_classes(b - 1);
        }
        for (auto &rot : rotations)
            if (rot.remaining)
                throw std::logic_error("Unprocessed words");
        for (int d = 0; d <= r; ++d) {
            auto &h = hist[d];
            U mass = 0;
            for (U j = 2; j < h.size(); ++j)
                mass += j * h[j];
            if (mass > unique)
                throw std::logic_error("Multiplicity sum");
            h[1] = unique - mass;
            for (U j = 1; j < h.size(); ++j)
                if (h[j])
                    std::cout << m << "," << k << "," << n << "," << H + d << "," << starts
                              << "," << unique << "," << carries << "," << j << "," << h[j]
                              << "\n";
        }
    }
};
int main(int argc, char **argv) {
    if (argc != 6 && argc != 8)
        throw std::invalid_argument(
            "Use m k cut min_depth bucket_bits [witness_depth output]");
    int m = std::stoi(argv[1]), k = std::stoi(argv[2]), n = std::stoi(argv[3]),
        H = std::stoi(argv[4]), g = std::stoi(argv[5]);
    if (m < 2 || m > 41 || k < 1 || k > m || n <= 0 || n >= m || n > 30 || m - n > 20 ||
        g < 0 || g > H || g > 19 || H > m || m - H > 20 || m - g > 26)
        throw std::invalid_argument("Parameter range");
    Sweep sweep(m, k, n, H, g);
    if (argc == 8) {
        sweep.witness_depth = std::stoi(argv[6]);
        if (sweep.witness_depth < H || sweep.witness_depth > m)
            throw std::invalid_argument("Witness depth");
        sweep.witnesses.exceptions(std::ios::badbit | std::ios::failbit);
        sweep.witnesses.open(argv[7]);
        sweep.witnesses << "m,k,h,address,occupancy,input\n";
    }
    sweep.run();
    if (argc == 8)
        sweep.witnesses.close();
}
