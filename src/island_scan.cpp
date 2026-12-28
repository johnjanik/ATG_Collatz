// Exhaust the shortcut endpoint image after a fixed number of divisions.
// A hit means the first visit to 1 takes strictly more than 'level' divisions.
// The Python verifier inverts the retained endpoint pairs to recover the starts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifndef ISLAND_JUMP
#define ISLAND_JUMP 16
#endif

using U = std::uint64_t;
using Wide = __uint128_t;
using Lists = std::vector<std::vector<U>>;
constexpr int jump = ISLAND_JUMP;
static_assert(jump >= 8 && jump <= 16);
constexpr U short_limit = U(1)<<54, small = U(1)<<21;
struct Block { std::uint32_t mul, add; };
std::array<Block, 1<<jump> block;
std::array<unsigned,small> tail;
U power[32];

void init() {
    power[0]=1;
    for (int i=1; i<32; ++i) power[i]=3*power[i-1];
    for (U x=0; x<block.size(); ++x) {
        U y=x;
        int w=0;
        for (int i=0; i<jump; ++i) {
            if (y&1) { y=3*y+1; ++w; }
            y/=2;
        }
        block[x]={std::uint32_t(power[w]),std::uint32_t(y)};
    }
    for (U x=2; x<small; ++x) {
        Wide y=x;
        unsigned t=0;
        while (y>=x) {
            if (y>>124 || ++t>10000) throw std::overflow_error("small orbit");
            y=(y&1 ? 3*y+1 : y)/2;
        }
        tail[x]=t+tail[U(y)];
    }
}

// Each list contains distinct T^r(x) for 0<=x<2^r at that parity weight.
// Lifting x by 2^r adds 3^w to the endpoint, reversing its parity.
Lists image(int r) {
    Lists p={{0}};
    for (int i=0; i<r; ++i) {
        Lists z(i+2);
        for (int w=0; w<=i; ++w) {
            for (U y:p[w]) {
                U a=y+(y%2)*power[w], b=y+(1-y%2)*power[w];
                z[w].push_back(a/2);
                z[w+1].push_back((3*b+1)/2);
            }
        }
        for (auto &v:z) {
            std::sort(v.begin(),v.end());
            v.erase(std::unique(v.begin(),v.end()),v.end());
        }
        p.swap(z);
    }
    return p;
}

inline U advance(U x) {
    const auto b=block[x&(block.size()-1)];
    return (x>>jump)*b.mul+b.add;
}

inline Wide advance_large(Wide x) {
    if (x>>118) throw std::overflow_error("wide orbit");
    const auto b=block[U(x)&(block.size()-1)];
    return (x>>jump)*b.mul+b.add;
}

// The initial short prefix can run past the first 1. Continuing around
// 1,2 only increases the corresponding upper bound on the delay.
unsigned cap_for_dyadic(int bits) {
    if (bits<=21) return *std::max_element(tail.begin(),tail.begin()+(U(1)<<bits));
    unsigned cap=0;
    const int split=19;
    auto p=image(split);
    for (int w=0; w<=split; ++w) {
        U step=power[w], size=U(1)<<(bits-split);
        const auto &v=p[w];
        #pragma omp parallel for reduction(max:cap) schedule(dynamic,64)
        for (std::size_t j=0; j<v.size(); ++j) {
            for (U u=0; u<size; ++u) {
                U y=v[j]+u*step;
                if (!y) continue;
                unsigned t=split;
                while (y>=small && y<short_limit) {
                    y=advance(y);
                    t+=jump;
                    if (t>5000) throw std::overflow_error("dyadic delay");
                }
                Wide x=y;
                while (x>=small) {
                    x=advance_large(x);
                    t+=jump;
                    if (t>5000) throw std::overflow_error("dyadic delay");
                }
                cap=std::max(cap,t+tail[U(x)]);
            }
        }
    }
    return cap;
}

bool late(U y,int i,int level,U bound,int early) {
    if (y<=2 || (y<bound && i<=early)) return false;
    Wide x=y;
    while (i+jump<level) {
        x=advance_large(x);
        i+=jump;
        if (x<=2 || (x<bound && i<=early)) return false;
    }
    for (;i<level;++i) {
        if (x<=2) return false;
        if (x>>124) throw std::overflow_error("final step");
        x=(x&1 ? 3*x+1 : x)/2;
    }
    return x>1;
}

struct Hit { U seed, high; };
int main(int argc,char **argv) {
    if (argc!=5) throw std::invalid_argument("Use limit split level cap_bits");
    U limit=std::stoull(argv[1]);
    int r=std::stoi(argv[2]), level=std::stoi(argv[3]), bits=std::stoi(argv[4]);
    if (limit>100000000000ULL || r<1 || r>27 || bits<0 || bits>32 ||
        level<=r+1 || level>5000) throw std::invalid_argument("parameters");
    init();
    const U bound=U(1)<<bits, high=(limit>>r)+1;
    const unsigned cap=cap_for_dyadic(bits);
    const int early=level-int(cap);
    std::cerr<<"cap "<<bits<<" "<<cap<<", prune through "<<early<<std::endl;
    auto p=image(r);
    std::cout<<"weight,endpoint,high\n";
    for (int w=0;w<=r;++w) {
        const auto &v=p[w];
        const U step=power[w];
        std::vector<Hit> hits;
        #pragma omp parallel
        {
            std::vector<Hit> local;
            #pragma omp for schedule(dynamic,64)
            for (std::size_t j=0;j<v.size();++j) {
                U y=v[j], u=0;
                if (r<=early && y<bound) u=(bound-1-y)/step+1;
                if (r+4*jump<level && r+4*jump<=early && y+step*high<short_limit) {
                    // Interleave independent input lifts. Recheck in wide
                    // arithmetic on any possible intermediate overflow.
                    for (;u+8<=high;u+=8) {
                        U z[8], highbits[8]={};
                        for (int a=0;a<8;++a) z[a]=y+step*(u+a);
                        for (int t=0;t<4;++t) {
                            for (int a=0;a<8;++a) {
                                highbits[a]|=z[a];
                                z[a]=advance(z[a]);
                            }
                        }
                        for (int a=0;a<8;++a) {
                            if (highbits[a]>=short_limit) {
                                if (late(y+step*(u+a),r,level,bound,early))
                                    local.push_back({y,u+a});
                            } else if (z[a]>=bound && late(z[a],r+4*jump,level,bound,early))
                                local.push_back({y,u+a});
                        }
                    }
                }
                for (;u<high;++u)
                    if (late(y+step*u,r,level,bound,early)) local.push_back({y,u});
            }
            #pragma omp critical
            hits.insert(hits.end(),local.begin(),local.end());
        }
        std::sort(hits.begin(),hits.end(),[](auto a,auto b){
            return a.seed==b.seed ? a.high<b.high : a.seed<b.seed;
        });
        for (auto h:hits) std::cout<<w<<','<<h.seed<<','<<h.high<<'\n';
        std::cout.flush();
        std::cerr<<"weight "<<w<<" seeds "<<v.size()<<" hits "<<hits.size()<<std::endl;
    }
}
