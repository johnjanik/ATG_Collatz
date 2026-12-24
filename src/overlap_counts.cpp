// Exact integer inputs to the overlap bounds in note/shift-overlap.tex.
// The CSV contains histograms. No floating point enters the certificate.
// Example: ./overlap_counts 19 12 86 45 > data/overlap_19_12.csv
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using List = std::vector<int>;

struct Bits {
    int words;
    std::vector<u64> bits;
    Bits(int rows, int columns) : words((columns + 63) / 64), bits(u64(rows) * words) {}
    void set(int row, int i) { bits[u64(row) * words + i / 64] |= u64(1) << (i % 64); }
    int intersection(int i, int j) const {
        const u64 *a = bits.data() + u64(i) * words, *b = bits.data() + u64(j) * words;
        u64 total = 0;
        for (int k = 0; k < words; ++k)
            total += __builtin_popcountll(a[k] & b[k]);
        return int(total);
    }
};

// Histogram by source rank and intersection size. For columns, small
// autocorrelations can be used as upper bounds without computing the
// actual intersection. Record the distinction in the output.
struct Histogram {
    int width;
    std::vector<u64> counts;
    explicit Histogram(int max_rank) : width(max_rank + 1), counts(u64(width) * width) {}
    void add(int r, int c) { ++counts[u64(r) * width + c]; }
    void write(const std::string &label) const {
        for (int r = 0; r < width; ++r)
            for (int c = 0; c < width; ++c) {
                u64 count = counts[u64(r) * width + c];
                if (count)
                    std::cout << label << ',' << r << ',' << c << ',' << count << '\n';
            }
    }
};

int main(int argc, char **argv) {
    if (argc != 5)
        throw std::invalid_argument("Use m k rank_cutoff autocorrelation_cap");
    int m = std::stoi(argv[1]), k = std::stoi(argv[2]), cut = std::stoi(argv[3]),
        cap = std::stoi(argv[4]);
    if (m < 1 || m > 19 || k < 1 || k > m || cut < 1 || cap < 0)
        throw std::invalid_argument("Invalid parameters");
    int q = 1 << m, mask = q - 1;
    List need(2 * m + 1);
    u64 pow3 = 1;
    for (int j = 1; j <= 2 * m; ++j) {
        need[j] = need[j - 1];
        if (pow3 < (u64(1) << j)) {
            pow3 *= 3;
            ++need[j];
        }
    }
    if (k < need[m])
        throw std::invalid_argument("First weight is too small");
    List x, y, xid(q, -1), yid(q, -1);
    int starts = 0;
    for (int a = 0; a < q; ++a) {
        u64 z = a;
        int w = 0;
        bool first = true, second = true;
        for (int j = 1; j <= m; ++j) {
            w += int(z & 1);
            z = (z & 1) ? (3 * z + 1) / 2 : z / 2;
            first &= w >= need[j];
            second &= w + k >= need[m + j];
        }
        if (first && w == k) {
            ++starts;
            int t = int(z & mask);
            if (xid[t] < 0) {
                xid[t] = int(x.size());
                x.push_back(t);
            }
        }
        if (second) {
            yid[a] = int(y.size());
            y.push_back(a);
        }
    }
    // Find the smallest positive period of Y. Every subgroup is dyadic.
    int period = q;
    while (period > 1) {
        bool smaller = true;
        for (int v : y)
            if (yid[(v + period / 2) & mask] < 0) {
                smaller = false;
                break;
            }
        if (!smaller)
            break;
        period /= 2;
    }
    int g = q / period;
    if (u64(x.size()) * (x.size() + y.size()) > u64(1500000000))
        throw std::invalid_argument("This instance exceeds the small-scale enumeration budget");
    List rank(period), autocorr(q);
    for (int a : x) {
        for (int b : x)
            ++autocorr[(b + q - a) & mask];
        for (int b : y) {
            int d = (b + q - a) & mask;
            if (d < period)
                ++rank[d];
        }
    }
    int maxr = *std::max_element(rank.begin(), rank.end());
    if (maxr > 3000)
        throw std::invalid_argument("Rank histogram would be too large");
    List freq(maxr + 1), S;
    for (int s = 0; s < period; ++s) {
        ++freq[rank[s]];
        if (rank[s] >= cut)
            S.push_back(s);
    }
    int n = int(S.size());
    if (n == 0)
        throw std::invalid_argument("No shifts selected");
    if (u64(n) * g * y.size() > u64(8000000000))
        throw std::invalid_argument("Raise rank cutoff");
    Bits rows(n, int(x.size())), cols(n * g, int(y.size()));
    for (int i = 0; i < n; ++i) {
        int check = 0;
        for (int a : x) {
            int b = (a + S[i]) & mask;
            if (yid[b] < 0)
                continue;
            ++check;
            rows.set(i, xid[a]);
            for (int h = 0; h < g; ++h)
                cols.set(i * g + h, yid[(b + h * period) & mask]);
        }
        if (check != rank[S[i]])
            throw std::logic_error("Row count mismatch");
    }
    Histogram row(maxr), col(maxr), bound(maxr);
    // Each pair of cosets is visited once. For reversed column pairs,
    // changing h to -h preserves the histogram by translation.
    for (int i = 0; i < n; ++i) {
        int s = S[i], r = rank[s];
        for (int j = i; j < n; ++j) {
            int t = S[j], v = rank[t];
            if (i != j) {
                int c = rows.intersection(i, j);
                row.add(r, c);
                row.add(v, c);
            }
            for (int h = (i == j ? 1 : 0); h < g; ++h) {
                int a = autocorr[(t + h * period + q - s) & mask];
                bool upper = (a > 0 && a <= cap);
                int c = upper ? std::min({a, r, v})
                              : (a == 0 ? 0 : cols.intersection(i * g, j * g + h));
                Histogram &dst = upper ? bound : col;
                dst.add(r, c);
                if (i != j)
                    dst.add(v, c);
            }
        }
    }
    std::cout << "kind,rank,overlap,count\n";
    auto meta = [](const char *key, u64 val) { std::cout << key << ",0,0," << val << '\n'; };
    meta("m", m);
    meta("k", k);
    meta("starts", starts);
    meta("X", x.size());
    meta("Y", y.size());
    meta("period", period);
    meta("cutoff", cut);
    meta("cap", cap);
    for (int r = 0; r <= maxr; ++r)
        if (freq[r])
            std::cout << "cosets," << r << ",0," << freq[r] << '\n';
    row.write("rows");
    col.write("columns");
    bound.write("column_bound");
}
