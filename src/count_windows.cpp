// Enumerate no-descent windows for the shortcut map T. Compile with
// g++ -std=c++17 -O3 count_windows.cpp -o count_windows
// Run ./count_windows 32 to print a CSV for 8 <= m <= 32, or omit 32.
// For the range m <= 34, all multiplications fit in unsigned __int128.
// This tests only the stated finite windows. No convergence cutoff is used.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
using u64 = std::uint64_t;
using wide = unsigned __int128;
u64 pow3[36], power, one, two, min_one, min_two;
int threshold[70], m;
void visit(int t, int k, u64 x, u64 y) {
    // x consists of the t chosen low bits, y = T^t(x). Adding 2^t to x
    // adds 3^k to y. The parity constraint determines the new bit.
    if (t == m) {
        u64 start = power + x;
        wide state = y + pow3[k];
        ++one;
        min_one += k == threshold[m];
        for (int s = 0; s < m; ++s) {
            state = (state & 1) ? (3 * state + 1) / 2 : state / 2;
            if (state < start)
                return;
        }
        ++two;
        min_two += k == threshold[m];
        return;
    }
    for (int b = 0; b <= 1; ++b) {
        if (k + b < threshold[t + 1])
            continue;
        u64 bit = (y & 1) ^ b;
        u64 z = y + bit * pow3[k];
        visit(t + 1, k + b, x + (bit << t), b ? (3 * z + 1) / 2 : z / 2);
    }
}
int main(int argc, char **argv) {
    int stop = (argc > 1 ? std::stoi(argv[1]) : 32);
    if (stop < 8 || stop > 34)
        throw std::invalid_argument("Use a limit from 8 to 34");
    pow3[0] = 1;
    for (int i = 1; i <= 35; ++i)
        pow3[i] = pow3[i - 1] * 3;
    int k = 0;
    for (int t = 1; t <= stop; ++t) {
        if (pow3[k] < (u64(1) << t))
            ++k;
        threshold[t] = k;
    }
    std::cout << "m,k_min,one_block,two_blocks,one_min,two_min" << std::endl;
    for (m = 8; m <= stop; ++m) {
        power = u64(1) << m;
        for (int t = 1; t <= m; ++t) {
            // With h odd steps the additive term is at most (3/2)^h-1. Every
            // subcritical prefix has already fallen below its start.
            int h = threshold[t] - 1;
            if (wide((u64(1) << t) - pow3[h]) * power <=
                (wide(pow3[h] - (u64(1) << h)) << (t - h)))
                throw std::logic_error("Prefix pruning is invalid");
        }
        one = two = min_one = min_two = 0;
        visit(0, 0, 0, 0);
        std::cout << m << ',' << threshold[m] << ',' << one << ',' << two << ',' << min_one
                  << ',' << min_two << std::endl;
    }
}
