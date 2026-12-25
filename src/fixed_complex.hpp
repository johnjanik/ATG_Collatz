#pragma once
// Shared fixed-point primitives for the two ternary certificates.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using I = std::int64_t;
using W = __int128;
constexpr I unit = I(1) << 59;
struct Value {
    I x, y;
};
inline Value multiply(Value a, Value b) {
    return {I((W(a.x) * b.x - W(a.y) * b.y) / unit),
            I((W(a.x) * b.y + W(a.y) * b.x) / unit)};
}
inline std::vector<Value> powers(Value base, int count) {
    std::vector<Value> p(count);
    if (W(base.x) * base.x + W(base.y) * base.y > W(unit + 3) * (unit + 3))
        throw std::runtime_error("root too large");
    p[0] = {unit, 0};
    for (int j = 1; j < count; ++j)
        p[j] = multiply(p[j - 1], base);
    return p;
}
inline std::string digits(W x) {
    std::string s;
    do {
        s += char('0' + int(x % 10));
        x /= 10;
    } while (x);
    std::reverse(s.begin(), s.end());
    return s;
}
