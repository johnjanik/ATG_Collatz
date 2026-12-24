// Form one integer difference C-[2^(m+h) v]_D per representative and v.
// Return child-size histograms. Python evaluates the powers with big integers.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using U = std::uint64_t;
using I = std::uint32_t;

struct Word {
    U x, t;
};

struct Census {
    int m, k, h, n = 0;
    U Q, D = 1, H, V;
    std::vector<Word> words;
    std::vector<U> keys;
    std::vector<std::unordered_map<U, U>> hist;
    std::vector<U> singletons;

    Census(int length, int weight, int depth) : m(length), k(weight), h(depth) {
        if (m < 4 || m > 30 || k < 1 || k > 19 || k > m || h < 1 || h > m)
            throw std::invalid_argument("m k h outside supported range");
        Q = U(1) << m;
        H = U(1) << h;
        for (int i = 0; i < k; ++i)
            D *= 3;
        V = (D + k * D / (3 * Q)) / H;
        if (D < Q || 2 * V + 1 >= D || V > 512)
            throw std::invalid_argument("width");
        while (3 * (U(1) << n) <= (3 + k) * D)
            ++n;
        hist.resize(n + 1);
        singletons.resize(n + 1);
    }
    // x is the least prefix input, y is the current shortcut iterate.
    void walk(int i, int w, U x, U y, U pow3) {
        if (pow3 < (U(1) << i) || w > k || w + m - i < k)
            return;
        if (i == m) {
            words.push_back({x, y});
            return;
        }
        for (U bit = 0; bit < 2; ++bit) {
            U y0 = y + bit * pow3;
            bool odd = y0 & 1;
            walk(i + 1, w + odd, x + (bit << i), odd ? (3 * y0 + 1) / 2 : y0 / 2,
                 odd ? 3 * pow3 : pow3);
        }
    }
    static U reverse(U u) {
        u = ((u & 0x5555555555555555ULL) << 1) | ((u >> 1) & 0x5555555555555555ULL);
        u = ((u & 0x3333333333333333ULL) << 2) | ((u >> 2) & 0x3333333333333333ULL);
        u = ((u & 0x0f0f0f0f0f0f0f0fULL) << 4) | ((u >> 4) & 0x0f0f0f0f0f0f0f0fULL);
        return __builtin_bswap64(u);
    }
    void generate() {
        walk(0, 0, 0, 0, 1);
        U mask = Q - 1;
        std::sort(words.begin(), words.end(), [&](Word a, Word b) {
            U i = a.t & mask, j = b.t & mask;
            return i == j ? a.x < b.x : i < j;
        });
        words.erase(
            std::unique(words.begin(), words.end(),
                        [&](Word a, Word b) { return (a.t & mask) == (b.t & mask); }),
            words.end());
        if (words.size() * (2 * V + 1) > 250000000)
            throw std::invalid_argument("table size");
        keys.reserve(words.size() * (2 * V + 1));
        U step = (Q * H) % D;
        // unsigned subtraction followed by reversing the low n bits
        for (auto [x, t] : words) {
            U c = Q * t - D * x;
            if (!c || 3 * c > k * D)
                throw std::logic_error("C outside survival bounds");
            U r = (D - (step * V) % D) % D;
            for (U j = 0; j <= 2 * V; ++j) {
                keys.push_back(reverse(c - r) >> (64 - n));
                r += step;
                if (r >= D)
                    r -= D;
            }
        }
        std::sort(keys.begin(), keys.end());
    }
    void split(int i, I first, I last) {
        if (first == last)
            return;
        if (last - first == 1) {
            ++singletons[i];
            return;
        }
        if (i == n) {
            ++hist[i][U(last - first) << 32];
            return;
        }
        U boundary = (keys[first] >> (n - i) << (n - i)) | (U(1) << (n - i - 1));
        I mid = std::lower_bound(keys.begin() + first, keys.begin() + last, boundary) -
                keys.begin();
        I a = mid - first, b = last - mid;
        ++hist[i][(U(std::max(a, b)) << 32) + std::min(a, b)];
        split(i + 1, first, mid);
        split(i + 1, mid, last);
    }
    void print() {
        std::cout << n << "," << V << "," << words.size() << "\n";
        U total = 0;
        for (int i = 0; i <= n; i++) {
            total += singletons[i];
            if (total)
                hist[i][U(1) << 32] += total;
            for (auto [z, f] : hist[i])
                std::cout << i << "," << (z >> 32) << "," << I(z) << "," << f << "\n";
        }
    }
};

int main(int argc, char **argv) {
    if (argc != 4)
        throw std::invalid_argument("m k h");
    Census data(std::stoi(argv[1]), std::stoi(argv[2]), std::stoi(argv[3]));
    data.generate();
    data.split(0, 0, data.keys.size());
    data.print();
}
