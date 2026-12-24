// Exact histograms of high-bit addresses in positive-slope parity paths.
// g++ -O3 -std=c++17 address_moments.cpp -o address_moments
// ./address_moments 22 > address_counts.csv
// All cyclic convolutions are computed exactly modulo a prime greater
// than every histogram entry. The displayed roots use long double.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using u64 = uint64_t;
using i64 = int64_t;
using wide = unsigned __int128;
constexpr int P = 998244353;
int power(int a, int b) {
    i64 y = 1;
    for (i64 x = a; b; b >>= 1, x = x * x % P)
        if (b & 1)
            y = y * x % P;
    return int(y);
}
void transform(vector<int> &v, bool inverse) {
    int n = v.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int b = n >> 1;
        for (; j & b; b >>= 1)
            j ^= b;
        j ^= b;
        if (i < j)
            swap(v[i], v[j]);
    }
    for (int h = 1; h < n; h <<= 1) {
        int r = power(3, (P - 1) / (2 * h));
        if (inverse)
            r = power(r, P - 2);
        for (int i = 0; i < n; i += 2 * h) {
            i64 w = 1;
            for (int j = i; j < i + h; ++j, w = w * r % P) {
                int a = v[j], b = int(v[j + h] * w % P);
                v[j] = a + b >= P ? a + b - P : a + b;
                v[j + h] = a - b < 0 ? a - b + P : a - b;
            }
        }
    }
    if (inverse) {
        int inv = power(n, P - 2);
        for (int &x : v)
            x = int(i64(x) * inv % P);
    }
}
wide step(wide x) { return (x & 1) ? (3 * x + 1) / 2 : x / 2; }
int main(int argc, char **argv) {
    int top = argc > 1 ? stoi(argv[1]) : 22;
    if (top < 8 || top > 22)
        throw invalid_argument("use a maximum in 8..22");
    cout << "m,total_words,h_1,min,max,argmax,mean,max_over_mean,normalized_32_root" << endl;
    for (int m = 8; m <= top; ++m) {
        int n = 1 << m, mask = n - 1;
        vector<int> need(2 * m + 1);
        wide d = 1;
        for (int j = 1; j <= 2 * m; ++j) {
            need[j] = need[j - 1];
            if (d < (wide(1) << j)) {
                d *= 3;
                ++need[j];
            }
        }
        // rows[k] is the multiset of T^m(a) mod n for viable first words.
        // threshold[v] is the minimum first weight permitting continuation v.
        vector<vector<int>> rows(m + 1);
        vector<int> threshold(n), hist(n);
        for (int a = 0; a < n; ++a) {
            wide z = a;
            int k = 0;
            bool ok = true;
            for (int j = 1; j <= m; ++j) {
                k += z & 1;
                z = step(z);
                ok &= k >= need[j];
                threshold[a] = max(threshold[a], need[m + j] - k);
            }
            if (ok)
                rows[k].push_back(int(z & mask));
        }
        int slope = 1;
        for (int k = 0; k <= m; ++k, slope = (slope * 3) & mask) {
            if (rows[k].empty())
                continue;
            // Correlation at shift 3^k*u is convolution with the first
            // multiset reflected. No fresh upper bits are sampled.
            vector<int> l(n), r(n);
            for (int z : rows[k])
                ++l[(-z) & mask];
            for (int z = 0; z < n; ++z)
                r[z] = threshold[z] <= k;
            transform(l, false);
            transform(r, false);
            for (int z = 0; z < n; ++z)
                l[z] = int(i64(l[z]) * r[z] % P);
            transform(l, true);
            for (int u = 0; u < n; ++u)
                hist[u] += l[(i64(slope) * u) & mask];
        }
        u64 count = 0;
        for (int x : hist) {
            if (x < 0 || x > n)
                throw logic_error("range");
            count += x;
        }
        vector<u64> ways(2 * m + 1);
        ways[0] = 1;
        for (int j = 1; j <= 2 * m; ++j)
            for (int k = j; k >= 0; --k)
                ways[k] = k >= need[j] ? ways[k] + ways[k - 1] : 0;
        u64 total = 0;
        for (u64 x : ways)
            total += x;
        if (total != count)
            throw logic_error("DP mismatch");
        // Direct check of all addresses through m=10, then selected addresses.
        for (int u = 0; u < n; ++u) {
            if (m > 10 && u != 0 && u != 1 && u != n - 1 && u != n / 3)
                continue;
            int check = 0;
            for (int a = 0; a < n; ++a) {
                wide z = wide(n) * u + a;
                int k = 0, j = 1;
                for (; j <= 2 * m; ++j) {
                    k += z & 1;
                    z = step(z);
                    if (k < need[j])
                        break;
                }
                check += j > 2 * m;
            }
            if (check != hist[u])
                throw logic_error("direct count mismatch");
        }
        auto [lo, hi] = minmax_element(hist.begin(), hist.end());
        long double mean = (long double)count / n, s = 0;
        for (int x : hist)
            s += pow(x / mean, 32);
        cout << m << ',' << total << ',' << hist[1] << ',' << *lo << ',' << *hi << ','
             << (hi - hist.begin()) << ',' << setprecision(12) << mean << ',' << *hi / mean
             << ',' << pow(s / n, 1.L / 32) << endl;
    }
}
