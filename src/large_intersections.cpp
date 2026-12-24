// Complete high-overlap histograms for the dyadic shift tensor.
// For each source coset representative s, compare R_s against every other
// representative, and C_s against every other shift including its own coset.
// The index below finds ALL intersections strictly larger than 2r/3.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using u64 = std::uint64_t;
using List = std::vector<int>;

struct Neighbors {
    int n;
    std::vector<unsigned char> in;
    std::vector<List> pairs;
    explicit Neighbors(int period, const List &values) : n(period), in(period), pairs(period) {
        List residues;
        for (int x : values) {
            int v = x & (n - 1);
            if (!in[v])
                residues.push_back(v);
            in[v] = 1;
        }
        for (int a : residues)
            for (int b : residues)
                pairs[(b + n - a) & (n - 1)].push_back(a);
    }

    // For rows use base=(x+s) in Y and test base+(t-s) in Y.
    // For columns use base=x in X and test base+(s-t) in X.
    // Repetitions modulo n retain their multiplicity among the r indices.
    void scan(const std::string &name, const std::vector<List> &bases, int width) const {
        const int mask = n - 1;
        std::vector<u64> histogram(width * width);
        List seen(n, -1);
        for (int s = 0; s < int(bases.size()); ++s) {
            const List &a = bases[s];
            int r = int(a.size()), groups = (r + 2) / 3;
            if (!r)
                continue;
            seen[0] = s;
            auto visit = [&](int delta) {
                if (seen[delta] == s)
                    return;
                seen[delta] = s;
                int common = 0;
                for (int x : a)
                    common += in[(x + delta) & mask];
                if (3 * common > 2 * r)
                    ++histogram[r * width + common];
            };
            // A large intersection misses fewer than ceil(r/3) points.
            // In the partition by index modulo 'groups' one entire part
            // survives. Each part has at most three entries.
            if (r == 1) {
                for (int d = 1; d < n; ++d)
                    visit(d);
                continue;
            }
            for (int i = 0; i < groups; ++i) {
                int b = a[i], c = a[i + groups],
                    e = (i + 2 * groups < r) ? a[i + 2 * groups] : -1;
                auto index = [&](int x, int y) { return (y + n - x) & mask; };
                if (e >= 0) {
                    if (pairs[index(b, e)].size() < pairs[index(b, c)].size())
                        std::swap(c, e);
                    if (pairs[index(c, e)].size() < pairs[index(b, c)].size())
                        std::swap(b, e);
                }
                for (int possible : pairs[index(b, c)]) {
                    int d = (possible + n - b) & mask;
                    if (e < 0 || in[(e + d) & mask])
                        visit(d);
                }
            }
        }
        for (int r = 1; r < width; ++r)
            for (int c = 0; c <= r; ++c) {
                auto v = histogram[r * width + c];
                if (v)
                    std::cout << name << "," << r << "," << c << "," << v << "\n";
            }
    }
};

int main(int argc, char **argv) {
    if (argc != 3)
        throw std::invalid_argument("Use m k");
    int m = std::stoi(argv[1]), k = std::stoi(argv[2]);
    if (m < 1 || m > 19 || k < 1 || k > m)
        throw std::invalid_argument("out of range");
    int q = 1 << m;
    List x, y;
    std::vector<bool> in_x(q), in_y(q);
    u64 scale = 1;
    for (int i = 0; i < k; ++i)
        scale *= 3;
    if (scale < u64(q))
        throw std::invalid_argument("ineligible weight");
    for (int a = 0; a < q; ++a) {
        u64 t = a, factor = 1;
        bool ok_x = true, ok_y = true;
        for (int i = 1; i <= m; ++i) {
            if (t & 1) {
                t = (3 * t + 1) / 2;
                factor *= 3;
            } else
                t /= 2;
            ok_x &= factor >= (u64(1) << i);
            ok_y &= factor * scale >= (u64(1) << (m + i));
        }
        int z = int(t & (q - 1));
        if (ok_x && factor == scale && !in_x[z]) {
            x.push_back(z);
            in_x[z] = true;
        }
        if (ok_y) {
            y.push_back(a);
            in_y[a] = true;
        }
    }
    int period = q;
    while (period > 1 &&
           std::all_of(y.begin(), y.end(), [&](int v) { return in_y[v ^ (period / 2)]; }))
        period /= 2;
    if (u64(x.size()) * y.size() > 100000000 || y.size() / (q / period) > 10000 ||
        x.size() > 8500)
        throw std::invalid_argument("instance too large for the pair lists");
    std::vector<List> rows(period), cols(period);
    for (int a : x)
        for (int b : y) {
            int s = (b + q - a) & (q - 1);
            if (s < period) {
                rows[s].push_back(b & (period - 1));
                cols[s].push_back(a);
            }
        }
    int width = 1;
    for (const auto &a : rows)
        width = std::max(width, int(a.size()) + 1);
    std::cout << "kind,rank,overlap,count\n";
    Neighbors(period, y).scan("rows", rows, width);
    Neighbors(q, x).scan("columns", cols, width);
}
