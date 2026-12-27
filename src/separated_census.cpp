// Exact bins at the true entropy depth. Read parities forward or choose
// odd times backwards, with an independent link formula in the second mode.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using u128 = __uint128_t;

struct Word {
    u64 bits, nu;
    int pos[24];
};

struct Census {
    int m, k, h, r;
    u64 d = 1, a = 1, inv = 1, size = 1;
    u64 powers[24] = {1};
    std::vector<u64> sorted;

    Census(int length, int weight, int depth, int trits):
        m(length), k(weight), h(depth), r(trits) {
        if (m < 8 || m > 34 || k < 1 || k > 22 || r < 1 || r > k || h < 0 || h > m)
            throw std::runtime_error("outside the finite census");
        for (int i = 1; i <= k; ++i) powers[i] = powers[i-1]*3;
        size = powers[r];
        d = powers[k];
        if (d/size > (u64(1) << (66-m))) throw std::runtime_error("bin width");
        for (int i = 0; i < m+h; ++i) {
            a = a*2 % d;
            inv = (inv % 2 ? inv+d : inv)/2;
        }
    }

    void record(u64 bits, u64 link) {
        // Survival fixes the first two bits to 11. Discard those bits only.
        const u64 z = (u128(link)*inv % d)/size;
        sorted.push_back((z << (m-2)) | (bits >> 2));
    }

    void forward(int time, int count, u64 bits, u64 link) {
        if (count == k) {
            record(bits, link);
            return;
        }
        const u64 bit = u64(1) << time;
        if (powers[count] >= 2*bit && time < m-k+count)
            forward(time+1, count, bits, link);
        forward(time+1, count+1, bits+bit, 3*link+bit);
    }

    void backward(int i, int upper, u64 bits, u64 link) {
        if (i < 0) {
            record(bits, link);
            return;
        }
        for (int t = i; t < upper && (u64(1) << t) <= powers[i]; ++t)
            backward(i-1, t, bits+(u64(1) << t), link+(powers[k-1-i] << t));
    }

    Word unpack(u64 code) const {
        Word w{};
        w.bits = ((code % (u64(1) << (m-2))) << 2)+3;
        int rank = 0;
        u64 link = 0;
        for (int i = m-1; i >= 0; --i) if ((w.bits >> i) & 1) {
            w.pos[rank] = i;
            link += powers[rank++] << i;
        }
        const u64 residue = u128(link)*inv % d;
        w.nu = residue % size;
        if (rank != k || residue/size != code >> (m-2)) throw std::runtime_error("word");
        return w;
    }

    void compare(std::ostream &summary, std::ostream &samples) const {
        u64 all = 0, pure = 0, translated = 0, bins = 0, complete_bins = 0;
        for (std::size_t i = 0, end; i < sorted.size(); i = end) {
            u64 bin = sorted[i] >> (m-2);
            end = i+1;
            while (end < sorted.size() && (sorted[end] >> (m-2)) == bin) ++end;
            ++bins;
            if (end-i < 3) continue;
            std::vector<Word> row;
            for (auto j = i; j < end; ++j) row.push_back(unpack(sorted[j]));
            bool any = false;
            // The reference is distinguished. Put the larger absolute gap first.
            for (auto &p : row) for (auto &x : row) for (auto &y : row) {
                int g = int(x.nu)-int(p.nu), f = int(y.nu)-int(p.nu);
                if (f == 0 || std::abs(g) <= std::abs(f)) continue;
                ++all;
                u64 u = std::abs(g)*a % d, v = std::abs(f)*a % d;
                int b = 0, l = 0, n = 0, bm = 0, quiet = 0;
                for (int j = 0; j < k; ++j) {
                    auto sign = [j](const Word &w) { return 1-2*(w.pos[j] & 1); };
                    int sx = (g > 0 ? 1 : -1)*(sign(x)-sign(p));
                    int sy = (f > 0 ? 1 : -1)*(sign(y)-sign(p));
                    bool diff = (sx-sy)%3 != 0;
                    bool move = x.pos[j] != y.pos[j];
                    if (u%3 != v%3) {
                        if (diff) ++n;
                        else { ++b; bm += move; }
                    } else if (diff) ++l;
                    else quiet += move;
                    u /= 3;
                    v /= 3;
                }
                const bool separated = b && l && !n;
                const bool recurrent = m == 34 && g == 22 && f == 1;
                pure += separated;
                any |= separated;
                translated += recurrent;
                if (separated || recurrent)
                    samples << m << ',' << bin << ',' << p.bits << ',' << x.bits << ','
                            << y.bits << ',' << p.nu << ',' << g << ',' << f << ',' << b
                            << ',' << l << ',' << n << ',' << bm << ',' << quiet << '\n';
            }
            complete_bins += any;
        }
        summary << m << ',' << k << ',' << h << ',' << r << ',' << sorted.size() << ','
                << bins << ',' << all << ',' << pure << ',' << complete_bins << ','
                << translated << '\n';
    }
};

int main(int argc, char **argv) {
    if (argc != 4) return 1;
    std::ofstream summary(argv[2]), samples(argv[3]);
    summary << "m,k,h,trits,words,bins,distinct_gaps,separated,distinct_bins,offsets_34\n";
    samples << "m,bin,reference,larger,smaller,nu,gap1,gap2,carry,cancel,both_differ,"
               "moved_carry,moved_quiet\n";
    int m, k, h, r;
    while (std::cin >> m >> k >> h >> r) {
        Census run(m, k, h, r);
        if (std::string(argv[1]) == "forward") run.forward(0, 0, 0, 0);
        else if (std::string(argv[1]) == "backward") run.backward(k-1, m, 0, 0);
        else return 1;
        std::sort(run.sorted.begin(), run.sorted.end());
        run.compare(summary, samples);
    }
    return summary && samples ? 0 : 1;
}
