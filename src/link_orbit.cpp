// Segmented primitive ternary transform for the link estimates.
// Evaluate independent halves of the segment index range with fresh warmups.
// Three short phase tables keep every power product in signed fixed point.
#include "fixed_complex.hpp"
#include <array>
#include <thread>

namespace {
constexpr int bits = 13, radix = 1 << bits;
constexpr I mask = radix - 1;
constexpr int warm = 64, den = 2048;
#ifdef LINK_SIXTH
int num;
#else
constexpr int num = 1295;
#endif

constexpr I pow3(int r) { return r == 0 ? 1 : 3 * pow3(r - 1); }

Value mul(Value a, Value b) {
    // Arithmetic shifts round toward minus infinity. Each coordinate
    // differs from the exact fixed-point product by less than one unit.
    return {I((W(a.x) * b.x - W(a.y) * b.y) >> 59), I((W(a.x) * b.y + W(a.y) * b.x) >> 59)};
}
static_assert((-3 >> 1) == -2 && (W(-3) >> 1) == -2);
struct Table {
    I mod;
    std::array<std::vector<Value>, 3> root;

    void read(int r) {
        int depth;
        mod = pow3(r);
        if (!(std::cin >> depth) || depth != r || mod >= (I(1) << (3 * bits)))
            throw std::runtime_error("bad depth");
        for (auto &list : root) {
            Value x;
            if (!(std::cin >> x.x >> x.y))
                throw std::runtime_error("missing seed");
            list = powers(x, radix);
        }
    }
    Value angle(I k) const {
        return mul(mul(root[0][k & mask], root[1][(k >> bits) & mask]),
                   root[2][k >> (2 * bits)]);
    }
};

Value lookup(const std::vector<Value> &p, I j) {
    if (p.empty())
        return {unit, 0};
    I n = p.size();
    j %= 2 * n;
    if (j < 0)
        j += 2 * n;
    if (j < n)
        return p[j];
    return {p[j - n].x, -p[j - n].y};
}

struct Lane {
    I k;
    Value f{0, 0};
    void start(I exp, I mod, int steps) {
        k = 1;
        for (I b = 2; exp; exp >>= 1, b = I(W(b) * b % mod))
            if (exp & 1)
                k = I(W(k) * b % mod);
        while (steps-- > 0)
            k = (k + (k & 1) * mod) / 2;
    }
    void step(const Table &tab, Value prev) {
        Value z = mul(tab.angle(k), prev);
        f = {I((num * W(z.x) + (den - num) * W(f.x)) >> 11),
             I((num * W(z.y) + (den - num) * W(f.y)) >> 11)};
        k *= 2;
        if (k >= tab.mod)
            k -= tab.mod;
    }
};

void add(W &moment, Value z) {
    W sq = ((W(z.x) * z.x + W(z.y) * z.y) >> 59) + 1;
    if (sq >= 2 * unit || moment >= (W(1) << 124))
        throw std::overflow_error("power sum");
#ifdef LINK_SIXTH
    W fourth = ((sq * sq) >> 59) + 1;
    moment += fourth * sq;
#else
    moment += sq * sq;
#endif
}
} // namespace

int main(int argc, char **argv) {
#ifdef LINK_SIXTH
    if (argc != 4)
        return 1;
    num = std::stoi(argv[3]);
    if (!(0 < num && num < den))
        return 1;
#else
    if (argc != 3)
        return 1;
#endif
    int stored = std::stoi(argv[1]), depth = std::stoi(argv[2]);
    if (!(0 < stored && stored < depth && depth <= 23))
        return 1;
    std::vector<Value> prev;
    for (int r = 1; r <= stored; ++r) {
        Table t;
        t.read(r);
        Lane row;
        row.start(0, t.mod, warm);
        W sum = 0;
        std::vector<Value> next(t.mod / 3);
        for (I j = -warm; j < t.mod / 3; ++j) {
            if (j >= 0) {
                next[j] = row.f;
                add(sum, row.f);
            }
            row.step(t, lookup(prev, j));
        }
        std::cout << r << "," << digits(2 * sum) << std::endl;
        prev.swap(next);
    }
    int levels = depth - stored;
    const I length = pow3(stored);
    const int extra = warm * levels;
    std::vector<Table> tab(levels);
    for (int i = 0; i < levels; ++i)
        tab[i].read(stored + 1 + i);
    std::vector<W> left(levels), right(levels);
    auto run = [&](I lo, I hi, std::vector<W> &sum) {
        std::vector<std::vector<Lane>> rows(levels);
        for (int i = 0; i < levels; ++i) {
            rows[i].resize(pow3(i));
            for (I a = 0; a < pow3(i); ++a)
                rows[i][a].start(lo + a * length, tab[i].mod, extra);
        }
        for (I j = lo - extra; j < hi; ++j) {
            for (int i = levels - 1; i > 0; --i) {
                auto &list = rows[i];
                I width = rows[i - 1].size();
                for (int piece = 0; piece < 3; ++piece)
                    for (I a = 0; a < width; ++a) {
                        auto &lane = list[piece * width + a];
                        Value z = rows[i - 1][a].f;
                        if (piece == 1)
                            z.y = -z.y;
                        if (j >= lo)
                            add(sum[i], lane.f);
                        lane.step(tab[i], z);
                    }
            }
            auto &lane = rows[0][0];
            if (j >= lo)
                add(sum[0], lane.f);
            lane.step(tab[0], lookup(prev, j));
        }
    };
    std::thread worker(run, 0, length / 2, std::ref(left));
    run(length / 2, length, right);
    worker.join();
    for (int i = 0; i < levels; ++i)
        std::cout << stored + 1 + i << "," << digits(2 * (left[i] + right[i])) << std::endl;
}
