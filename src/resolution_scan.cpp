// Exact primary visits for 8y < n <= 16y, y >= 2, stratified by ceil(log2(16y)).
// Once the path is in a cached orbit, its future maximum certifies an early exit.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
constexpr int cap = 4096;

U step(U x) {
    if ((x & 1) == 0) return x/2;
    if (x > (std::numeric_limits<U>::max()-1)/3)
        throw std::overflow_error("shortcut");
    return (3*x+1)/2;
}

struct Row {
    U visits=0, grids=0, late10=0, late12=0, late15=0, possible=0;
    U start=0, target=0;
    int last=0, odd=0;

    void add(U n, U y, int e, int w, int m) {
        ++visits;
        // The interval of compatible resolutions before the scale cut
        // is floor(E/2)+1 through E inclusive.
        grids += (e+1)/2;
        late10 += (e >= 10*m);
        late12 += (e >= 12*m);
        late15 += (e >= 15*m);
        possible += (e >= 19*(m-1));
        if (e>last) {
            start=n;
            target=y;
            last=e;
            odd=w;
        }
    }
};

int main(int argc,char** argv) {
    if (argc!=3 && argc!=4)
        throw std::invalid_argument("resolution_scan bits cache_bits [late.csv]");
    std::ofstream late;
    if (argc==4) {
        late.exceptions(std::ios::badbit | std::ios::failbit);
        late.open(argv[3]);
        late<<"bits,start,target,time,odd\n";
    }
    const int bits=std::stoi(argv[1]), cache=std::stoi(argv[2]);
    if (bits<5 || bits>30 || cache<1 || cache>std::min(24,bits))
        throw std::invalid_argument("unsupported bit or cache depth");
    const U bound=U(1)<<bits, cutoff=U(1)<<cache;
    std::vector<U> peak(cutoff+1);
    std::vector<int> time(cutoff+1);
    peak[1]=1;
    for (U n=2;n<=cutoff;++n) {
        U x=n, high=n;
        int t=0;
        do {
            if (++t>cap) throw std::runtime_error("cache cap");
            x=step(x);
            high=std::max(high,x);
        } while (x>=n);
        peak[n]=std::max(high,peak[x]);
        time[n]=t+time[x];
        if (time[n]>cap) throw std::runtime_error("cached length");
    }

    std::vector<Row> rows(bits+1);
    for (U n=17;n<=bound;++n) {
        const U low=(n+15)/16, high=std::min((n-1)/8,bound/16);
        int e=0,w=0;
        U y=n;
        while (y!=1) {
            if (y<=cutoff && peak[y]<low) {
                if (time[y]+e>cap) throw std::runtime_error("full length");
                break;
            }
            if (++e>cap) throw std::runtime_error("path cap");
            w+=y&1;
            y=step(y);
            if (y>=low && y<=high) {
                int m=68-__builtin_clzll(y-1); // 4+bit_length(y-1)
                rows[m].add(n,y,e,w,m);
                if (argc==4 && e >= 17*(m-1))
                    late<<m<<','<<n<<','<<y<<','<<e<<','<<w<<'\n';
            }
        }
    }
    if (argc==4) late.close();
    std::cout<<"bits,visits,grid_incidents,at_10m,at_12m,at_15m,at_19prev,"
                "last_time,first_start,target,odd\n";
    for (int m=5;m<=bits;++m) {
        const Row& a=rows[m];
        std::cout<<m<<','<<a.visits<<','<<a.grids<<','<<a.late10<<','<<a.late12
                 <<','<<a.late15<<','<<a.possible<<','<<a.last<<','<<a.start
                 <<','<<a.target<<','<<a.odd<<'\n';
    }
}
