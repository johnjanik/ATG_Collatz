// Exclude large entropy-depth classes by revealing low bits of floor(Q*c/D).
// Mode 0 retains all possible distinct rows. Mode 1 requires Psi > 1 on each
// pair, a necessary condition for the separated tuples in the research note.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
using W = __int128;
using Bits = unsigned __int128;
using U = std::uint64_t;
constexpr unsigned bound = 116, capacity = 3600;

namespace {
int m, k, h, target, mode, period;
W Q, D, H;
W three[bound], upper[bound], lower[bound][bound], term[bound][bound];
int need[bound];
struct Label {
    W offset, raw;
    int lift;
};
struct State {
    Bits state;
    W diff;
    int id, weight;
};
Label labels[capacity];
State active[bound][capacity];
bool compatible[capacity][capacity];
U counts[bound];
int nlabels;

W smooth(W a) {
    if (!a)
        throw std::logic_error("Valuation of zero");
    if (a < 0)
        a = -a;
    W z = a;
    while (z % 2 == 0)
        z /= 2;
    while (z % 3 == 0)
        z /= 3;
    return a / z;
}

void build_labels() {
    three[0] = 1;
    for (int j = 1; j <= k; j++)
        three[j] = 3 * three[j - 1];
    D = three[k];
    if (D < Q || D >= 2 * Q || D + 1 >= 128 * H)
        throw std::invalid_argument("Sieve lift range");
    for (int i = 0; i <= m; i++) {
        while (three[need[i]] < (W(1) << i))
            need[i]++;
        need[i] = std::max(need[i], k - m + i);
        for (int w = need[i]; w <= std::min(k, i); w++) {
            // Earliest possible remaining ones are consecutive.
            lower[i][w] = (three[k - w] - (W(1) << (k - w))) << i;
            if (w < k)
                term[i][w] = three[k - w - 1] << i;
        }
    }
    // Latest possible position of each one, using the slope at the preceding step.
    for (int j = k - 1; j >= 0; j--) {
        int i = m - k + j;
        while ((W(1) << i) > three[j])
            --i;
        upper[j] = upper[j + 1] + (three[k - j - 1] << i);
    }
    for (int v = 0; v * H <= D + upper[0] / Q; v++) {
        // Divide 2^(m+h)*v by D without forming the full numerator.
        W z = 0, r = v;
        if (r >= D)
            throw std::invalid_argument("Long division range");
        for (int i = 0; i < m + h; i++) {
            z *= 2;
            r *= 2;
            if (r >= D) {
                r -= D;
                ++z;
            }
        }
        for (int j = -1; r + D * j <= upper[0]; j++) {
            W raw = r + D * j;
            if (raw + D <= lower[0][0])
                continue;
            if (nlabels == capacity)
                throw std::overflow_error("Too many labels");
            labels[nlabels] = {z - j, raw, v};
            active[0][nlabels] = {Bits(z - j), raw, nlabels, 0};
            ++nlabels;
        }
    }
    if (mode)
        for (int i = 0; i < nlabels; i++)
            for (int j = 0; j < i; j++) {
                const Label &a = labels[i], &b = labels[j];
                int dv = a.lift - b.lift;
                W dx = a.offset - b.offset;
                W dc = a.raw - b.raw;
                if (dv % period == 0 || dx == 0 || dc == 0)
                    continue;
                if (dc < 0)
                    dc = -dc;
                W core = dv / smooth(dv);
                // Rearranged to avoid the potentially wide product D*smooth(dx).
                bool ok = smooth(dx) <= (dc * core - 1) / D;
                compatible[i][j] = compatible[j][i] = ok;
            }
}

// Greedily cover vertices by independent sets. If fewer than target colors
// suffice, no clique of the requested size can occur. False positives are safe.
bool possible_clique(const State *states, int size, int forbidden) {
    U colors[10] = {};
    int used = 0;
    for (int i = 0; i < size; i++) {
        if (labels[states[i].id].lift % 3 == forbidden)
            continue;
        int color = 0;
        const bool *edge = compatible[states[i].id];
        for (; color < used; color++) {
            U bits = colors[color];
            while (bits && !edge[states[__builtin_ctzll(bits)].id])
                bits &= bits - 1;
            if (!bits)
                break;
        }
        if (color == used && ++used >= target)
            return true;
        colors[color] |= U(1) << i;
        if (used + size - i - 1 < target)
            return false;
    }
    return false;
}

void visit(int i, int count) {
    State *states = active[i];
    // At least one residue v mod 3 is forbidden, since 3 never divides t.
    U seen[3] = {};
    for (int j = 0; j < count; ++j) {
        int v = labels[states[j].id].lift;
        seen[v % 3] |= U(1) << (v % period);
    }
    bool pass = false;
    for (int forbidden = 0; forbidden < 3; forbidden++) {
        U allowed = seen[(forbidden + 1) % 3] | seen[(forbidden + 2) % 3];
        if (__builtin_popcountll(allowed) < target)
            continue;
        if (!mode || count > 48 || possible_clique(states, count, forbidden)) {
            pass = true;
            break;
        }
    }
    if (!pass)
        return;
    if (++counts[i] == 0)
        throw std::overflow_error("Level count");
    if (i == m)
        return;
    for (int b = 0; b <= 1; b++) {
        int next = 0;
        for (int j = 0; j < count; ++j) {
            auto [z, c, id, w] = states[j];
            // Low bits suffice. At least 128-i bits are still exact after i shifts.
            Bits t = z + (b ? three[w] : 0);
            if (t & 1) {
                if (w >= k)
                    continue;
                t = (3 * t + 1) >> 1;
                c -= term[i][w++];
            } else
                t >>= 1;
            if (w < need[i + 1] || c > upper[w] || c + D <= lower[i + 1][w])
                continue;
            active[i + 1][next++] = {t, c, id, w};
        }
        if (next >= target)
            visit(i + 1, next);
    }
}
} // namespace
int main(int argc, char **argv) {
    if (argc != 6)
        throw std::invalid_argument("Use m k h target mode");
    m = std::stoi(argv[1]);
    k = std::stoi(argv[2]);
    h = std::stoi(argv[3]);
    target = std::stoi(argv[4]);
    mode = std::stoi(argv[5]);
    if (m < 8 || m > 114 || k < 1 || k > 72 || k > m || h < m - 6 || h > m || target < 2 ||
        target > 9 || mode < 0 || mode > 1)
        throw std::invalid_argument("Parameter range");
    Q = W(1) << m;
    H = W(1) << h;
    period = 1 << (m - h);
    build_labels();
    visit(0, nlabels);
    for (int i = 0; i <= m; i++)
        std::cout << m << "," << k << "," << h << "," << target << "," << mode << ","
                  << nlabels << "," << i << "," << counts[i] << "\n";
}
