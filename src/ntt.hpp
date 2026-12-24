#pragma once
#include <cstdint>
#include <stdexcept>
#include <vector>

// Cyclic convolution by a pair of radix-two transforms. The forward
// transform emits frequencies in reversed-bit order. The inverse consumes
// the same order, so pointwise products need no separate permutation.
namespace ntt {
using Word = std::uint32_t;
using Large = std::uint64_t;
template <Word P, Word generator> struct Plan {
    static constexpr Word modulus = P;
    static Word power(Large x, Word b) {
        Large y = 1;
        for (; b; b >>= 1, x = x * x % P)
            if (b & 1)
                y = y * x % P;
        return Word(y);
    }
    static Word reduce(Large x) { return Word(x < P ? x : x - P); }
    static void transform(std::vector<Word> &v, bool inverse) {
        int n = int(v.size());
        if (n <= 0 || (n & (n - 1)) || (P - 1) % n)
            throw std::invalid_argument("NTT length");
        for (int h = inverse ? 1 : n / 2; h > 0 && h < n; h = inverse ? 2 * h : h / 2) {
            Word root = power(generator, (P - 1) / (2 * h));
            if (inverse)
                root = power(root, P - 2);
            for (int i = 0; i < n; i += 2 * h) {
                Large w = 1;
                for (int j = i; j < i + h; ++j, w = w * root % P) {
                    Large a = v[j], b = v[j + h];
                    if (inverse)
                        b = b * w % P;
                    v[j] = reduce(a + b);
                    Word diff = reduce(a + P - b);
                    v[j + h] = inverse ? diff : Word(diff * w % P);
                }
            }
        }
        if (inverse) {
            Large inv = power(n, P - 2);
            for (Word &x : v)
                x = Word(x * inv % P);
        }
    }
    static void convolve(std::vector<Word> &a, std::vector<Word> &b) {
        if (a.size() != b.size())
            throw std::invalid_argument("Unequal lengths");
        transform(a, false);
        transform(b, false);
        for (std::size_t i = 0; i < a.size(); ++i)
            a[i] = Word(Large(a[i]) * b[i] % P);
        transform(a, true);
    }
};
using Short = Plan<998244353, 3>;  // 119 * 2^23 + 1
using Long = Plan<3221225473u, 5>; //   3 * 2^30 + 1
} // namespace ntt
