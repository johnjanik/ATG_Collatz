// Independent count at one depth, via two forward shortcut trajectories.
// For each residue c modulo 2^h report a histogram of the masks with bit
// j set precisely when c + j*2^h is an actual (unreduced) endpoint.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U = std::uint64_t;
using Wide = unsigned __int128;
using Small = std::uint16_t;

struct Part {
    U out;
    Small lift;
};
struct Rotation {
    U add;
    Small lift;
    bool subtract;
    const std::vector<Part> *prefix;
    std::size_t pos, remaining;
};

struct Counter {
    const int m, k, n, h, g, len;
    const U q, depth, span, base;
    std::vector<U> three, inv, frequency;
    std::vector<std::vector<Part>> lists;
    std::vector<Rotation> rotations;
    std::vector<Small> occupied;
    std::vector<unsigned> touched;
    U starts = 0, carry = 0;

    Counter(int m, int k, int n, int h, int g)
        : m(m), k(k), n(n), h(h), g(g), len(m - n), q(U(1) << m), depth(U(1) << h),
          span(depth >> g), base(U(1) << len), three(k + 1, 1), inv(k + 1, 1),
          frequency(65536), lists(k + 1), occupied(span) {
        for (int i = 1; i <= k; ++i) {
            three[i] = 3 * three[i - 1];
            for (U j = 2; j < base; j *= 2)
                if ((inv[i] * three[i]) & j)
                    inv[i] += j;
            if (inv[i] * three[i] % base != 1)
                throw std::logic_error("Inverse");
        }
        if (three[k] + (three[k] * k) / (3 * q) >= 16 * depth)
            throw std::invalid_argument("Mask too narrow");
    }

    // Lift the next input bit. Exactly one of a and a+3^v is odd.
    void first(int i, int v, U a) {
        if (three[v] < (U(1) << i) || k - v > m - i)
            return;
        if (i == n) {
            U x = (-a * inv[v]) % base;
            U out = U(Wide(three[k - v]) * (a + three[v] * x) / base);
            lists[v].push_back({out, Small(x)});
            return;
        }
        U other = a + three[v];
        first(i + 1, v, (a % 2 ? other : a) / 2);
        if (v < k)
            first(i + 1, v + 1, (3 * (a % 2 ? a : other) + 1) / 2);
    }
    void second(int v) {
        auto &p = lists[v];
        if (p.empty())
            return;
        std::sort(p.begin(), p.end(),
                  [&](Part a, Part b) { return a.out % depth < b.out % depth; });
        // Iterate each possible initial residue of the short trajectory.
        for (U b0 = 0; b0 < base; ++b0) {
            U b = b0;
            int w = v;
            for (int i = n + 1; i <= m; ++i) {
                if (b & 1) {
                    b = (3 * b + 1) / 2;
                    ++w;
                } else
                    b /= 2;
                if (w > k || three[w] < (U(1) << i)) {
                    w = -1;
                    break;
                }
            }
            if (w != k)
                continue;
            U y = (b0 * inv[v]) % base;
            U out = b + U(Wide(three[k - v]) * (three[v] * y - b0) / base);
            for (bool sub : {false, true}) {
                // Subtract in the unsigned ring. An accepted pair always gives a
                // nonnegative integer less than 2^64 after adding the first part.
                U add = out - (sub ? three[k] : 0);
                U start = (-add) % depth;
                auto it = std::lower_bound(p.begin(), p.end(), start,
                                           [&](Part x, U z) { return x.out % depth < z; });
                rotations.push_back({add, Small(y), sub, &p,
                                     it == p.end() ? 0 : std::size_t(it - p.begin()),
                                     p.size()});
            }
        }
    }
    void bucket(U lower) {
        for (auto &rot : rotations) {
            const auto &p = *rot.prefix;
            std::size_t pos = rot.pos;
            while (rot.remaining) {
                Part x = p[pos];
                U t = x.out + rot.add;
                U c = t % depth;
                if (c >= lower + span)
                    break;
                if ((x.lift + rot.lift >= base) == rot.subtract) {
                    if (c < lower || t >= 16 * depth)
                        throw std::logic_error("Ordering");
                    unsigned key = c - lower;
                    if (!occupied[key])
                        touched.push_back(key);
                    occupied[key] |= 1u << (t >> h);
                    ++starts;
                    carry += rot.subtract;
                }
                --rot.remaining;
                if (++pos == p.size())
                    pos = 0;
            }
            rot.pos = pos;
        }
        for (unsigned index : touched) {
            ++frequency[occupied[index]];
            occupied[index] = 0;
        }
        touched.clear();
    }
    void run() {
        first(0, 0, 0);
        for (int v = 0; v <= k; ++v)
            second(v);
        for (U a = 0; a < depth; a += span)
            bucket(a);
        for (auto &rot : rotations)
            if (rot.remaining)
                throw std::logic_error("Unprocessed words");
        for (unsigned mask = 1; mask < frequency.size(); ++mask)
            if (frequency[mask])
                std::cout << m << "," << k << "," << n << "," << h << "," << starts << ","
                          << carry << "," << mask << "," << frequency[mask] << "\n";
    }
};
int main(int argc, char **argv) {
    if (argc != 6)
        throw std::invalid_argument("Use m k cut depth bucket_bits");
    int m = std::stoi(argv[1]), k = std::stoi(argv[2]), n = std::stoi(argv[3]),
        h = std::stoi(argv[4]), g = std::stoi(argv[5]);
    if (m < 2 || m > 41 || k < 1 || k > 27 || k > m || n <= 0 || n >= m || n > 30 ||
        m - n > 15 || g < 0 || g > h || g > 19 || h > m || h - g > 25)
        throw std::invalid_argument("Parameter range");
    Counter(m, k, n, h, g).run();
}
