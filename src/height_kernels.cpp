// Upper lists for correlations with a relative multiplier 3^d.
// The output runs are merged by height_kernels.py using integer powers.
#include "ntt.hpp"
#include "rank_count.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
using ntt::Word;
using Ranks = std::vector<RankCount>;
using List = std::vector<U>;
using Class = std::array<List, 2>; // mean, absolute half-difference
using Level = std::vector<std::vector<Class>>;
constexpr U scale = U(1) << 19;
constexpr U grid = U(1) << 42;

U up(Wide a, U den) {
    Wide v = (a + den - 1) / den;
    if (v > UINT64_MAX)
        throw std::overflow_error("upper list overflow");
    return U(v);
}

Ranks bins(RankCount size, U width) {
    Ranks result{0};
    // One entry per rank up to width. Then width bins per doubling.
    RankCount step = 1, threshold = 2 * width;
    for (RankCount j = 0; j < size;) {
        if (j == threshold) {
            step += step;
            threshold += threshold;
        }
        j += step;
        result.push_back(j);
    }
    assert(result.back() == size);
    return result;
}

template <class P> std::vector<Word> correlation(const std::vector<Word> &f, Word slope) {
    // sum_x f(x) f(3^d x + t) is the convolution of f with
    // the push-forward of f by multiplication by -3^d.
    Word n = f.size();
    auto c = f;
    std::vector<Word> a(n);
    for (Word x = 0; x < n; ++x)
        a[(-slope * x) & (n - 1)] = f[x];
    P::convolve(c, a);
    return c;
}

std::vector<Class> seed(const std::vector<Word> &f, U energy, Word slope, const Ranks &points,
                        int mod) {
    Word n = f.size();
    auto p = ntt::Short::modulus, q = ntt::Long::modulus;
    auto a = correlation<ntt::Short>(f, slope);
    auto b = correlation<ntt::Long>(f, slope);
    U inv = ntt::Long::power(p, q - 2);
    auto read = [&](int j) {
        U delta = (U(b[j]) + q - a[j]) % q;
        U c = a[j] + U(p) * (delta * inv % q);
        assert(c <= energy);
        return c;
    };
    U den = 2 * U(n) * scale * scale, err = U(n) * (2 * scale + 1);
    std::vector<Class> out(mod);
    for (int h = 0; h < mod; ++h) {
        Class raw;
        for (Word j = h; j < n / 2; j += mod) {
            U x = read(j), y = read(j + n / 2);
            raw[0].push_back(up(Wide(x + y) * grid, den));
            raw[1].push_back(up(Wide(std::max(x, y) - std::min(x, y) + err) * grid, den));
        }
        for (int k = 0; k < 2; ++k) {
            auto &v = raw[k];
            std::sort(v.rbegin(), v.rend());
            for (size_t j = 0; j + 1 < points.size(); ++j)
                out[h][k].push_back(v[points[j].lo]);
        }
    }
    return out;
}

// Each half is already sorted. Merge with multiplicity, rounding each
// new bin up to the highest entry it contains.
List combine(const std::array<List, 2> &z, const Ranks &p, const Ranks &next) {
    size_t a[2] = {0, 0};
    RankCount count = 0;
    List out;
    out.reserve(next.size() - 1);
    while (out.size() + 1 < next.size()) {
        int k = a[0] == z[0].size() || (a[1] < z[1].size() && z[0][a[0]] < z[1][a[1]]);
        size_t j = a[k]++;
        count += p[j + 1] - p[j];
        while (next[out.size()] < count)
            out.push_back(z[k][j]);
    }
    assert(out.size() + 1 == next.size());
    return out;
}

// Lower bound for 4096 * distance / 2^exponent, rounded down.
// The caller guarantees 0 <= distance <= 2^exponent.
U fraction(RankCount distance, int exponent) {
    if (exponent <= 12)
        return U(distance.lo << (12 - exponent));
    int shift = exponent - 12;
    if (shift >= 128)
        return U(distance.hi >> (shift - 128));
    if (shift <= 64)
        return U(distance.lo >> shift);
    return U((distance.lo >> shift) | (distance.hi << (128 - shift)));
}

// Use the excess already paid on earlier ranks when compressing a merge.
// Within a bin the output is constant and between the first and last values.
// credit is a lower bound for prefix excess per current rank, scaled by 4096.
List compress(const std::array<List, 2> &z, const Ranks &p, const Ranks &next,
              const std::vector<int> &power) {
    size_t a[2] = {0, 0};
    RankCount end = 0;
    List out;
    out.reserve(next.size() - 1);
    U value = 0;
    Wide credit = 0;
    auto advance = [&]() {
        int k = a[0] == z[0].size() || (a[1] < z[1].size() && z[0][a[0]] < z[1][a[1]]);
        size_t j = a[k]++;
        end += p[j + 1] - p[j];
        value = z[k][j];
    };
    for (size_t i = 0; i + 1 < next.size(); ++i) {
        if (i && power[i] != power[i - 1])
            credit >>= 1;
        if (end == next[i])
            advance();
        U top = value;
        Wide gain = 0;
        while (end < next[i + 1]) {
            U old = value, remaining = fraction(next[i + 1] - end, power[i]);
            advance();
            gain += Wide(remaining) * (old - value);
        }
        U spend = U(std::min<Wide>(top - value, credit >> 12));
        out.push_back(top - spend);
        credit -= Wide(spend) << 12;
        credit += gain;
    }
    assert(end == next.back() && a[0] == z[0].size() && a[1] == z[1].size());
    return out;
}

Level extend(const Level &v, const Ranks &p, const Ranks &next, int mod, U t, U n,
             bool use_credit = false) {
    std::vector<int> power(next.size() - 1);
    RankCount size = 1;
    for (size_t i = 0; i < power.size(); ++i) {
        power[i] = i ? power[i - 1] : 0;
        if (!(next[i + 1] - next[i] == size)) {
            ++power[i];
            size += size;
        }
        assert(next[i + 1] - next[i] == size);
    }
    Level out(v.size() - 1, std::vector<Class>(mod));
    int three = 1, prev = 1;
    for (int d = 0; d < int(out.size()); ++d) {
        for (int h = 0; h < mod; ++h) {
            std::array<Class, 2> z;
            for (int b = 0; b < 2; ++b) {
                int y = h + b * mod;
                bool odd = y % 2;
                int u = odd ? (3 * y + 1) / 2 : y / 2;
                int w = odd ? (d == 0 ? (1 - 3 * y) / 2 : (y - prev) / 2) : (3 * y + 1 - three) / 2;
                const auto &left = v[d + odd][u % mod];
                const auto &right = v[std::abs(d - int(odd))][(w % mod + mod) % mod];
                U a = 2 * (n - t) * (odd ? t : n - t), c = 2 * t * (odd ? n - t : t);
                for (int k = 0; k < 2; ++k) {
                    auto &r = z[b][k];
                    r.reserve(p.size() - 1);
                    for (size_t j = 0; j + 1 < p.size(); ++j)
                        r.push_back(up(Wide(a) * left[k][j] + Wide(c) * right[k][j], n * n));
                }
            }
            for (int k = 0; k < 2; ++k)
                out[d][h][k] = use_credit
                    ? compress({std::move(z[0][k]), std::move(z[1][k])}, p, next, power)
                    : combine({std::move(z[0][k]), std::move(z[1][k])}, p, next);
        }
        prev = three;
        three = three * 3 % (2 * mod);
    }
    return out;
}

// Rank counts can exceed 64 bits, even with only a few bins per doubling.
std::string decimal(Wide v) {
    if (v <= UINT64_MAX)
        return std::to_string(U(v));
    return decimal(v / 10) + char('0' + v % 10);
}

std::string decimal(RankCount v) {
    if (!v.hi)
        return decimal(v.lo);
    // Every bin width is a power of two. In particular a nonzero high
    // limb means the low limb is zero. Emit an exact shifted integer.
    assert(v.lo == 0 && !(v.hi & (v.hi - 1)));
    std::string s = decimal(v.hi);
    for (int i = 0; i < 128; ++i) {
        int carry = 0;
        for (auto j = s.rbegin(); j != s.rend(); ++j) {
            int t = 2 * (*j - '0') + carry;
            *j = char('0' + t % 10);
            carry = t / 10;
        }
        if (carry)
            s.insert(s.begin(), '1');
    }
    return s;
}

void emit(const std::vector<Class> &v, const Ranks &points, int r, int slope) {
    // Values are constant over the indicated rank ranges within each class.
    for (size_t h = 0; h < v.size(); ++h)
        for (size_t j = 0; j + 1 < points.size(); ++j)
            std::cout << r << ' ' << slope << ' ' << h << ' ' << decimal(points[j + 1] - points[j])
                      << ' ' << v[h][0][j] << ' ' << v[h][1][j] << '\n';
}

int main(int argc, char **argv) {
    const bool credit = argc == 3 && std::string(argv[1]) == "--credit";
    const bool staged = credit || (argc == 3 && std::string(argv[1]) == "--staged");
    if (argc != 1 && !staged)
        return 1;
    std::ios::sync_with_stdio(false);
    int start, stop, bits;
    U width, t, n;
    if (!(std::cin >> start >> stop >> bits >> width >> t >> n) || bits < 1 || bits > 8 ||
        start <= bits || start > 20 || stop < start || stop > (credit ? 250 + bits : 240) || width < 1 || width > 256 ||
        (width & (width - 1)) || t >= n || n > 10000000)
        return 1;
    int mod = 1 << bits;
    Word size = 1u << start;
    std::vector<Word> weights(start + 1), f(size);
    for (auto &w : weights)
        if (!(std::cin >> w) || w >= ntt::Short::modulus)
            return 1;
    U energy = 0;
    for (Word x = 0; x < size; ++x) {
        U z = x;
        int w = 0;
        for (int j = 0; j < start; ++j) {
            w += int(z & 1);
            z = z % 2 ? (3 * z + 1) / 2 : z / 2;
        }
        f[x] = weights[w];
        energy += U(f[x]) * f[x];
        if (energy >= U(ntt::Short::modulus) * ntt::Long::modulus)
            return 1;
    }
    Ranks points = bins(size / 2 / mod, width);
    Word slope = 1;
    Level v;
    for (int d = 0; d <= stop - start; ++d) {
        v.push_back(seed(f, energy, slope, points, mod));
        slope = slope * 3 % size;
    }
    if (staged) {
        const int first = std::stoi(argv[2]);
        if (first < start || first > stop || (stop - first) % bits)
            return 1;
        for (int r = start; r < stop; ++r) {
            if (r >= first && (r - first) % bits == 0)
                emit(v[0], points, r, 0);
            Ranks next = bins(points.back() + points.back(), width);
            v = extend(v, points, next, mod, t, n, credit);
            points = std::move(next);
        }
        emit(v[0], points, stop, 0);
        return 0;
    }
    emit(v[0], points, start, 0);
    for (int r = start; r < stop; ++r) {
        emit(v[1], points, r, 1);
        Ranks next = bins(points.back() + points.back(), width);
        if (r + 1 < stop)
            v = extend(v, points, next, mod, t, n);
        points = std::move(next);
    }
}
