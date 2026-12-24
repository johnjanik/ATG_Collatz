// Coarsened ranks C_j(s) for every j-bit shift. Each count is a
// correlation of a SET of endpoints with a weighted continuation set.
// Each depth reports its counts and the signed differences between siblings.
#include "ntt.hpp"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using u64 = std::uint64_t;
using wide = unsigned __int128;
struct Prefix {
    int m, k;
    std::vector<int> need;
    std::vector<u64> three;
    std::vector<int> endpoints;
    Prefix(int length, int weight) : m(length), k(weight), need(2 * m + 1), three(m + 1, 1) {
        for (int i = 1; i <= m; i++)
            three[i] = 3 * three[i - 1];
        wide D = 1;
        for (int i = 1; i <= 2 * m; ++i) {
            need[i] = need[i - 1];
            if (D < (wide(1) << i)) {
                D *= 3;
                ++need[i];
            }
        }
    }
    // Append a parity bit, choosing the new bit of the starting integer
    // to make that parity hold. Prune using prefix weight and final k.
    void first(int j, int w, u64 t) {
        if (w < need[j] || w > k || w + m - j < k)
            return;
        if (j == m) {
            endpoints.push_back(int(t & ((u64(1) << m) - 1)));
            return;
        }
        for (int b = 0; b < 2; ++b) {
            u64 z = t + (((t & 1) ^ b) * three[w]);
            first(j + 1, w + b, b ? (3 * z + 1) / 2 : z / 2);
        }
    }
    template <class T> void report(int j, const std::vector<T> &values, int divisor = 1) {
        std::unordered_map<u64, int> freq;
        u64 sum = 0;
        for (u64 value : values) {
            if (value % divisor)
                throw std::logic_error("periodicity");
            ++freq[value / divisor];
            sum += value;
        }
        std::cout << j << " " << values[three[k] % values.size()] / divisor << " "
                  << freq.size() << " " << sum << "\n";
        for (auto [c, n] : freq)
            std::cout << c << " " << u64(n) * divisor << "\n";
    }
    // Entries at depth j give c_j. Pair the two lifts of each
    // (j-1)-bit address. Their signed difference is 2^(m-j+1) D_(j-1).
    template <class T> void differences(const std::vector<T> &values) {
        using Signed = std::int64_t;
        std::unordered_map<Signed, int> freq;
        int half = int(values.size() / 2);
        auto delta = [&](int i) { return Signed(values[i]) - Signed(values[i + half]); };
        for (int i = 0; i < half; ++i)
            ++freq[delta(i)];
        std::cout << delta(three[k] % half) << " " << freq.size() << "\n";
        for (auto [c, n] : freq)
            std::cout << c << " " << n << "\n";
    }
    // Directly test the full-depth correlation at three specified addresses.
    void verify(const std::vector<ntt::Word> &values, int divisor) const {
        const u64 mask = (u64(1) << m) - 1;
        for (u64 u : {u64(0), u64(1), mask}) {
            u64 shift = ((three[k] & mask) * u) & mask;
            u64 count = 0;
            for (int a : endpoints) {
                u64 t = (a + shift) & mask;
                int w = k;
                for (int i = 1; i <= m; ++i) {
                    w += t & 1;
                    if (w < need[m + i])
                        break;
                    if (i == m)
                        ++count;
                    t = (t & 1) ? (3 * t + 1) / 2 : t / 2;
                }
            }
            if (count * divisor != values[shift % values.size()])
                throw std::logic_error("direct full-depth count mismatch");
        }
    }
    void compute(int j) {
        // If the final threshold is unchanged, the last parity bit is free.
        // The two children of every (m-1)-bit shift then have equal counts.
        bool split = j == m && m >= 2 && need[2 * m] == need[2 * m - 1];
        if (split)
            --j;
        if (j > 29)
            throw std::invalid_argument("Uncompressed depth exceeds 29");
        int n = 1 << j;
        first(0, 0, 0);
        std::sort(endpoints.begin(), endpoints.end());
        auto starts = endpoints.size();
        endpoints.erase(std::unique(endpoints.begin(), endpoints.end()), endpoints.end());
        std::vector<ntt::Word> f(n), g(n);
        for (int a : endpoints)
            ++f[(-a) & (n - 1)];
        // ways[w] counts the m-j remaining parity sequences starting with
        // first weight k and second-block prefix weight w.
        std::vector<u64> ways(m + 2);
        for (int w = 0; w <= m; ++w)
            ways[w] = k + w >= need[2 * m];
        for (int i = m - 1; i >= j; --i)
            for (int w = 0; w <= i; ++w)
                ways[w] = (k + w >= need[m + i]) ? ways[w] + ways[w + 1] : 0;
        u64 ny = 0;
        for (int v = 0; v < n; ++v) {
            u64 t = v;
            int w = 0;
            bool ok = true;
            for (int i = 1; i <= j; ++i) {
                w += int(t & 1);
                t = (t & 1) ? (3 * t + 1) / 2 : t / 2;
                if (k + w < need[m + i]) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                g[v] = int(ways[w]);
                ny += g[v];
            }
        }
        u64 bound = endpoints.size() * u64(*std::max_element(g.begin(), g.end()));
        if (bound >= ntt::Long::modulus)
            throw std::logic_error("single transform modulus too small");
        std::cout << starts << " " << endpoints.size() << " " << ny << "\n";
        if (j <= 23 && bound < ntt::Short::modulus)
            ntt::Short::convolve(f, g);
        else
            ntt::Long::convolve(f, g);
        std::vector<ntt::Word>().swap(g);
        if (j == m || split)
            verify(f, split ? 2 : 1);
        if (split) {
            report(j + 1, f, 2);
            std::cout << "0 1\n0 " << n << "\n";
        }
        report(j, f);
        differences(f);
        // The smaller depths can have counts larger than the modulus.
        std::vector<u64> folded(n / 2);
        for (int i = 0; i < n / 2; ++i)
            folded[i] = u64(f[i]) + f[i + n / 2];
        std::vector<ntt::Word>().swap(f);
        for (int l = j - 1; l >= 0; --l) {
            report(l, folded);
            if (l)
                differences(folded);
            int half = int(folded.size() / 2);
            for (int i = 0; i < half; ++i)
                folded[i] += folded[i + half];
            folded.resize(half);
        }
    }
};
int main(int argc, char **argv) {
    std::ios::sync_with_stdio(false);
    if (argc != 4)
        throw std::invalid_argument("Use m k depth");
    int m = std::stoi(argv[1]), k = std::stoi(argv[2]), j = std::stoi(argv[3]);
    if (m < 1 || m > 30 || k < 1 || k > m || j < 1 || j > m)
        throw std::invalid_argument("out of range");
    Prefix(m, k).compute(j);
}
