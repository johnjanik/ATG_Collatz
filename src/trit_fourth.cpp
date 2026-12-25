// Fourth moment over primitive ternary characters. All values have 59
// fractional bits. The two certified roots at each level come from Python.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using I = std::int64_t;
using W = __int128;
constexpr I unit = I(1) << 59;
constexpr int radix = 32768, warmup = 64, last = 19;
constexpr int num = 637, den = 1000;
struct Value {
    I x, y;
};
Value multiply(Value a, Value b) {
    return {I((W(a.x) * b.x - W(a.y) * b.y) / unit),
            I((W(a.x) * b.y + W(a.y) * b.x) / unit)};
}
std::vector<Value> powers(Value base, int count) {
    std::vector<Value> p(count);
    if (W(base.x) * base.x + W(base.y) * base.y > W(unit + 3) * (unit + 3))
        throw std::runtime_error("root too large");
    p[0] = {unit, 0};
    for (int j = 1; j < count; ++j)
        p[j] = multiply(p[j - 1], base);
    return p;
}
std::string digits(W x) {
    std::string s;
    do {
        s += char('0' + int(x % 10));
        x /= 10;
    } while (x);
    std::reverse(s.begin(), s.end());
    return s;
}
int main() {
    // prev stores only a half orbit. The rest follows by conjugation.
    std::vector<Value> prev;
    int modulus = 1;
    for (int r = 1; r <= last; ++r) {
        const int half = modulus;
        modulus *= 3;
        int depth;
        Value base, stride;
        if (!(std::cin >> depth >> base.x >> base.y >> stride.x >> stride.y) ||
            depth != r)
            throw std::runtime_error("missing root pair");
        auto low = powers(base, radix),
             high = powers(stride, (modulus + radix - 1) / radix);
        std::vector<Value> next(r == last ? 0 : half);
        // Start with zero at j=-64. Compute f_r(2^(j+1)) from f_{r-1}(2^j)
        // and f_r(2^j), then take the half orbit j+1=0,...,half-1.
        I k = 1;
        for (int j = 0; j < warmup; ++j)
            k = (k + (k % 2) * modulus) / 2;
        Value f{0, 0};
        W moment = 0;
        int p = 0;
        if (r > 1) {
            const int period = 2 * int(prev.size());
            p = (period - warmup % period) % period;
        }
        for (int j = -warmup; j < half - 1; ++j) {
            Value z{unit, 0};
            if (r > 1) {
                int h = prev.size();
                z = prev[p < h ? p : p - h];
                if (p >= h)
                    z.y = -z.y;
                if (++p == 2 * h)
                    p = 0;
            }
            auto angle = multiply(low[k % radix], high[k / radix]);
            auto g = multiply(angle, z);
            f = {I((W(num) * g.x + W(den - num) * f.x) / den),
                 I((W(num) * g.y + W(den - num) * f.y) / den)};
            k *= 2;
            if (k >= modulus)
                k -= modulus;
            if (j < -1)
                continue;
            if (r != last)
                next[j + 1] = f;
            W squared = (W(f.x) * f.x + W(f.y) * f.y) / unit + 1;
            if (squared >= 2 * unit || moment >= (W(1) << 124))
                throw std::overflow_error("fourth sum");
            moment += squared * squared;
        }
        std::cout << r << "," << digits(2 * moment) << "\n";
        prev.swap(next);
    }
}
