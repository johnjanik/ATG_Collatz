// Count synchronized consecutive ternary prefixes for a fixed shortcut time.
// No floating point operations or Monte Carlo sampling.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
using I = std::uint32_t;

struct Entry { U value; int odd; };

Entry run(U x, int steps) {
    int w = 0;
    for (int i=0; i<steps; ++i) {
        if (x & 1) { x=3*x+1; ++w; }
        x /= 2;
    }
    return {x,w};
}

void count(int t) {
    if (t<1 || t>22) throw std::invalid_argument("time must be in [1,22]");
    const I size=I(1)<<t;
    // Bit r is set if the edge x -> 3x+r is balanced at t after
    // subtracting one odd input in the second path.
    std::vector<unsigned char> mask(size);
    for (I x=0; x<size; ++x) {
        const auto first=run(x,t);
        for (I r=0; r<3; ++r) {
            const auto next=run(3*x+r,t);
            if (first.value==next.value && first.odd==next.odd+1)
                mask[x] |= 1U<<r;
        }
    }
    std::vector<U> old(size,1), next(size);
    U total=size;
    for (int i=1; i<=t; ++i) {
        U success=0;
        for (I x=0; x<size; ++x) {
            U ways=0;
            for (I r=0; r<3; ++r)
                if (mask[x] & (1U<<r)) ways+=old[(3*x+r)&(size-1)];
            success+=ways;
            next[x]=ways;
        }
        total*=3;
        std::cout<<t<<','<<i<<','<<success<<','<<total<<'\n';
        old.swap(next);
    }
}

int main(int argc, char **argv) {
    std::cout<<"steps,extra_trits,synchronized,total\n";
    if (argc==1) {
        for (int t : {4,6,8,10,12,14,16,18,20,22}) count(t);
    } else {
        for (int i=1;i<argc;++i) count(std::atoi(argv[i]));
    }
}
