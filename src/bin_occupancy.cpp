// Branch on the quotient common to all words, with no shared profile.
// A node is a class of s = [A*z]_R specified by b = [-s/R] mod 2^i.
// For label nu and integer j, C = r_nu + j*D + G*s.  Each state
// stores the remaining constant r_nu + j*D - (prefix contribution)
// and the current Collatz iterate for a partial b, modulo 2^(128-i).
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using I = __int128;
using U = unsigned __int128;
using Count = std::uint64_t;
constexpr int limit = 116;

struct State {
    U orbit;
    I residual;
    int weight;
};
struct Bound {
    I lo, hi;
    bool operator<(const Bound &b) const { return lo < b.lo; }
};
int m, k, h, target, cut, common;
I D, G, R, three[limit+1], latest[limit+1], earliest[limit+1][limit+1];
int need[limit+1];
std::vector<State> active[limit+1];
std::vector<Bound> intervals;
Count widths[limit+1];
I witness = -1;
int largest;

std::string decimal(I value) {
    if (value < 0) return "-1";
    std::string s;
    do {
        s.push_back('0'+value%10);
        value /= 10;
    } while (value);
    return {s.rbegin(), s.rend()};
}

void initialize() {
    three[0] = 1;
    for (int j = 1; j <= k; ++j) three[j] = 3*three[j-1];
    D = three[k];
    if (D < (I(1)<<m) || D > (I(1)<<118)) throw std::invalid_argument("Modulus");
    I V = (D+k*D/(I(3)<<m))>>h;
    G = 1;
    while (3*G <= 2*V+1) G *= 3;
    R = D/G;
    if (G > 2187 || G > D) throw std::invalid_argument("Bin width");

    for (int i=0; i<=m; ++i) {
        while (three[need[i]] < (I(1)<<i)) ++need[i];
        need[i] = std::max(need[i], k-m+i);
        for (int w=need[i]; w<=std::min(i,k); ++w)
            earliest[i][w] = (three[k-w]-(I(1)<<(k-w)))<<i;
    }
    for (int w=k-1; w>=0; --w) {
        int t = m-k+w;
        while ((I(1)<<t) > three[w]) --t;
        latest[w] = latest[w+1]+(three[k-w-1]<<t);
    }
    for (I nu=0; nu<G; ++nu) {
        if (G > 1 && nu%3 == 0) continue;
        U floor = 0;
        I r = nu;
        for (int i=0; i<m+h; ++i) {
            r *= 2;
            floor = 2*floor+(r>=D);
            if (r>=D) r -= D;
        }
        for (I j=-1; r+j*D<=latest[0]; ++j)
            if (r+j*D+D-G >= earliest[0][0])
                active[0].push_back({floor-U(j),r+j*D,0});
    }
    for (int i=1; i<=m; ++i) active[i].reserve(active[0].size());
    intervals.reserve(active[0].size());
}

// Return an upper bound on the number of states alive at a common s.
// At depth m each remaining interval consists of one point if nonempty.
int capacity(int i, I residue) {
    I step = G<<i, first = G*residue;
    intervals.clear();
    for (const auto &p: active[i]) {
        I lo = std::max(earliest[i][p.weight]-p.residual,first);
        I hi = std::min(latest[p.weight]-p.residual,D-G);
        if (lo > hi) continue;
        // G*s must belong to the lattice first + step*Z. For the supported
        // range G is below 2^12 and i is at most 114.
        if (lo != first) lo = first+((lo-first+step-1)/step)*step;
        if (lo<=hi) intervals.push_back({lo,hi});
    }
    if (int(intervals.size()) < target) return 0;
    std::sort(intervals.begin(),intervals.end());
    int peak = 0;
    for (size_t a=target-1; a<intervals.size(); ++a) {
        int n=0;
        for (size_t b=0; b<=a; ++b)
            n += intervals[b].hi>=intervals[a].lo;
        if (n >= target && i<m) return n;
        if (n>peak) {
            peak=n;
            if (i==m && n>largest) witness=intervals[a].lo/G;
        }
    }
    return peak;
}

void search(int i, U address) {
    if (int(active[i].size()) < target) return;
    I residue=(-U(R)*address)&((U(1)<<i)-1);
    if (residue>=R) return;
    int n=capacity(i,residue);
    if (n<target) return;
    if (++widths[i]==0) throw std::overflow_error("Width");
    if (i==m) {
        largest=std::max(largest,n);
        return;
    }
    for (int b: {0,1}) {
        auto &next=active[i+1];
        next.clear();
        for (auto p: active[i]) {
            if (b) p.orbit += three[p.weight];
            if (p.orbit&1) {
                if (p.weight==k) continue;
                ++p.weight;
                p.orbit = 3*p.orbit+1;
                p.residual -= three[k-p.weight]<<i;
            }
            p.orbit >>= 1;
            if (p.weight < need[i+1] ||
                p.residual+D-G < earliest[i+1][p.weight] || p.residual > latest[p.weight])
                continue;
            if (i+1==cut && p.weight!=common) continue;
            next.push_back(p);
        }
        search(i+1,address+(U(b)<<i));
    }
}
} // namespace

int main(int argc,char **argv) {
    if (argc!=7) throw std::invalid_argument("Use m k h target cut weight");
    m=std::stoi(argv[1]); k=std::stoi(argv[2]); h=std::stoi(argv[3]);
    target=std::stoi(argv[4]); cut=std::stoi(argv[5]); common=std::stoi(argv[6]);
    if (m<1 || m>114 || k<=0 || k>m || k>74 || h<0 || h>m || target<1 ||
        cut<0 || cut>m || common<0 || common>std::min(cut,k))
        throw std::invalid_argument("Parameters");
    initialize();
    search(0,0);
    Count total=0,peak=0;
    int last=-1;
    for (int i=0; i<=m; ++i) {
        if (total+widths[i] < total) throw std::overflow_error("Total");
        total+=widths[i];
        peak=std::max(peak,widths[i]);
        if (widths[i]) last=i;
    }
    std::cout<<m<<','<<k<<','<<h<<','<<target<<','<<cut<<','<<common
             <<','<<decimal(G)<<','<<active[0].size()<<','<<last<<','<<peak
             <<','<<total<<','<<largest<<','<<decimal(witness)<<'\n';
}
