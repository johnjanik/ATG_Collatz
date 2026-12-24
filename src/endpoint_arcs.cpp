// Count rounded prefix phases by weight on a cyclic grid.
// endpoint_arcs.py supplies each transition offset and final covering width.
// At n <= 62 the first two positions are forced and the largest possible
// count per weight is at most choose(60,30), below 2^60.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>
using Count = std::uint64_t;
template <class Word> void compute(int n, int log_grid) {
    using Hist = std::vector<Word>;
    std::vector<Count> peak(n + 1, 0);
    peak[0] = 1;
    const int g = 1 << log_grid;
    std::vector<Hist> states(n + 1);
    states[0].resize(g);
    states[0][0] = 1;
    int lo = 0;
    Count three = 1;
    Hist spare;
    for (int i = 1; i <= n; ++i) {
        while (three < (Count(1) << i)) {
            three *= 3;
            ++lo;
        }
        for (int w = i; w >= lo; --w) {
            int shift;
            if (!(std::cin >> shift) || shift < 0 || shift > g)
                throw std::invalid_argument("Missing or invalid shift");
            auto &out = states[w];
            const auto &prev = states[w - 1];
            if (out.empty()) {
                if (spare.empty())
                    out.resize(g);
                else {
                    out.swap(spare);
                    std::fill(out.begin(), out.end(), 0);
                }
            }
            if (!prev.empty()) {
                if (peak[w] + peak[w - 1] > std::numeric_limits<Word>::max())
                    throw std::overflow_error("Use wide counters");
                Word high = 0;
                for (int t = 0; t < g - shift; ++t) {
                    out[t + shift] += prev[t];
                    high = std::max(high, out[t + shift]);
                }
                for (int t = g - shift; t < g; ++t) {
                    out[t - (g - shift)] += prev[t];
                    high = std::max(high, out[t - (g - shift)]);
                }
                peak[w] = high;
            }
        }
        if (!states[lo - 1].empty())
            states[lo - 1].swap(spare);
    }
    for (int w = lo; w <= n; ++w) {
        const auto &v = states[w];
        int width;
        if (!(std::cin >> width) || width < 1 || width > g)
            throw std::invalid_argument("Invalid arc width");
        Count total = 0, run = 0;
        for (int j = 0; j < g; ++j) {
            total += v[j];
            if (j < width)
                run += v[j];
        }
        Count best = run;
        for (int j = 0; j < g - 1; ++j) {
            run += v[(j + width) & (g - 1)];
            run -= v[j];
            best = std::max(best, run);
        }
        std::cout << w << " " << total << " " << best << "\n";
    }
}

int main() {
    int n, log_grid;
    if (!(std::cin >> n >> log_grid) || n < 2 || n > 62 || log_grid < 1 || log_grid > 25)
        throw std::invalid_argument("Unsupported prefix or grid");
    if (log_grid >= 20 && n <= 50)
        compute<std::uint32_t>(n, log_grid);
    else
        compute<std::uint64_t>(n, log_grid);
}
