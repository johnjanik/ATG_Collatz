// Primitive fourth moments at tilt 631/1000. Evaluate the last three
// levels together, using only a half orbit at depth 18 as input.
#include "fixed_complex.hpp"
#include <array>

constexpr I radix = 131072;
#ifndef STORED_LEVELS
#define STORED_LEVELS 18
#endif
constexpr int stored = STORED_LEVELS, warmup = 64;

I pow3(int j) {
    I v = 1;
    while (j-- > 0)
        v *= 3;
    return v;
}

struct Level {
    I modulus;
    std::vector<Value> low, high;
    W moment = 0;

    void load(int r) {
        int depth;
        Value x, y;
        if (!(std::cin >> depth >> x.x >> x.y >> y.x >> y.y) || depth != r)
            throw std::runtime_error("missing root pair");
        modulus = pow3(r);
        low = powers(x, radix);
        high = powers(y, int((modulus + radix - 1) / radix));
    }
    void add(Value z) {
        W sq = (W(z.x) * z.x + W(z.y) * z.y) / unit + 1;
        if (sq >= 2 * unit || moment >= (W(1) << 124))
            throw std::overflow_error("fourth moment overflow");
        moment += sq * sq;
    }
};

struct Lane {
    I k;
    Value f{0, 0};
    void start(I exponent, I modulus, int steps) {
        // The segment begins steps indices before exponent.
        I b = 2;
        k = 1;
        while (exponent > 0) {
            if (exponent % 2)
                k = I(W(k) * b % modulus);
            b = I(W(b) * b % modulus);
            exponent /= 2;
        }
        while (steps-- > 0)
            k = (k + (k % 2) * modulus) / 2;
    }
    void step(const Level &l, Value previous) {
        auto angle = multiply(l.low[k % radix], l.high[k / radix]);
        auto y = multiply(angle, previous);
        f = {I((631 * W(y.x) + 369 * W(f.x)) / 1000),
             I((631 * W(y.y) + 369 * W(f.y)) / 1000)};
        k *= 2;
        if (k >= l.modulus)
            k -= l.modulus;
    }
};

Value conjugate(Value z) { return {z.x, -z.y}; }

Value lookup(const std::vector<Value> &prev, I j) {
    if (prev.empty())
        return {unit, 0};
    I h = prev.size();
    j %= 2 * h;
    if (j < 0)
        j += 2 * h;
    return j < h ? prev[j] : conjugate(prev[j - h]);
}

int main() {
    std::vector<Value> prev;
    for (int r = 1; r <= stored; ++r) {
        Level level;
        level.load(r);
        Lane orbit;
        orbit.start(0, level.modulus, warmup);
        I limit = level.modulus / 3;
        std::vector<Value> out(limit);
        for (I j = -warmup; j < limit; ++j) {
            if (j >= 0) {
                level.add(orbit.f);
                out[j] = orbit.f;
            }
            orbit.step(level, lookup(prev, j));
        }
        prev.swap(out);
        std::cout << r << "," << digits(2 * level.moment) << std::endl;
    }
    // At j, evaluate all segments at the same offset from their starts.
    // Update from the deepest level first so each lane sees the old value.
    constexpr int levels = 3;
    constexpr int extra = levels * warmup;
    const I length = pow3(stored);
    std::array<Level, levels> top;
    std::array<std::vector<Lane>, levels> rows;
    for (int i = 0; i < levels; ++i) {
        top[i].load(stored + 1 + i);
        rows[i].resize(pow3(i));
        for (I t = 0; t < pow3(i); ++t)
            rows[i][t].start(t * length, top[i].modulus, extra);
    }
    for (I j = -extra; j < length; ++j) {
        for (int i = levels - 1; i >= 0; --i) {
            auto &r = rows[i];
            I width = r.size() / 3;
            for (I t = 0; t < I(r.size()); ++t) {
                if (j >= 0)
                    top[i].add(r[t].f);
                Value z;
                if (i == 0)
                    z = lookup(prev, j);
                else {
                    z = rows[i - 1][t % width].f;
                    if (t / width == 1)
                        z = conjugate(z);
                }
                r[t].step(top[i], z);
            }
        }
    }
    for (int i = 0; i < levels; ++i)
        std::cout << stored + 1 + i << "," << digits(2 * top[i].moment) << '\n';
}
