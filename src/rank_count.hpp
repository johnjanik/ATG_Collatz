// Rank counts between zero and 2^255 for the terminal list calculation.
// Only addition, subtraction and comparison are needed by the bin merge.
#pragma once
#include <cstdint>

struct RankCount {
    using Limb = __uint128_t;
    Limb lo, hi;
    RankCount(Limb x = 0, Limb y = 0) : lo(x), hi(y) {}
    friend bool operator==(RankCount a, RankCount b) {
        return a.lo == b.lo && a.hi == b.hi;
    }
    friend bool operator<(RankCount a, RankCount b) {
        return a.hi == b.hi ? a.lo < b.lo : a.hi < b.hi;
    }
    friend RankCount operator+(RankCount a, RankCount b) {
        return {a.lo + b.lo, a.hi + b.hi + (a.lo + b.lo < a.lo)};
    }
    friend RankCount operator-(RankCount a, RankCount b) {
        return {a.lo - b.lo, a.hi - b.hi - (a.lo < b.lo)};
    }
    RankCount &operator+=(RankCount b) { return *this = *this + b; }
};
