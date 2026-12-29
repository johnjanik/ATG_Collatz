// Exclude a least positive Collatz exception by descent or a smaller partner.
// No seed table is needed. Output counts describe the actual calculation.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
using W = __uint128_t;

constexpr int base = 4096, max_split = 32, limit = 2048;
constexpr int width = 12, block = 1 << width, trits = 5, mod = 243;
std::array<U, max_split+1> three;
struct Jump { U step, low; };
std::array<Jump,block> jumps;
struct Seed {
  U y;
  unsigned x;
  bool operator<(const Seed &other) const {
    return y < other.y || (y == other.y && x < other.x);
  }
};
std::array<std::vector<Seed>,max_split+1> lists;

void setup() {
  three[0]=1;
  for (int j=1; j<=max_split; ++j) three[j]=3*three[j-1];
  for (int x=2; x<base; ++x) {
    W y=x;
    int t=0;
    while (y>=unsigned(x)) {
      if (++t>limit || y>(~W(0)-1)/3) std::abort();
      y=(y&1 ? 3*y+1 : y)/2;
    }
  }
  for (int i=0; i<block; ++i) {
    U z=i;
    int d=0;
    for (int k=0; k<width; ++k) {
      if (z&1) { ++d; z=3*z+1; }
      z/=2;
    }
    jumps[i]={three[d],z};
  }
  // At a first failure of strict gain, T^k(x) <= (x+k/3) * 3^d / 2^k.
  for (int k=1; k<=max_split; ++k)
    for (int d=0; d<=k; ++d)
      if (three[d]<(U(1)<<k) &&
          W(3*base+k)*three[d]>=W(3*base)<<k) std::abort();
}

void extend(U a, U y, int k, int d, int split) {
  if (k==split) {
    lists[d].push_back({y,unsigned(a)});
    return;
  }
  for (int bit=0; bit<=1; ++bit) {
    U x=a+(U(bit)<<k), z=y+bit*three[d];
    int e=z&1;
    if (three[d+e]>(U(1)<<(k+1)))
      extend(x,(e ? 3*z+1 : z)/2,k+1,d+e,split);
  }
}

// Test all inverse words through five odd steps for a strictly smaller input.
// A reversed word of length k with 2^k < 3^d ends at a smaller positive integer.
bool smaller(int z, int k, int d) {
  if ((1<<k)<int(three[d])) return true;
  if (d>=trits || (1<<(k+1))>=mod) return false;
  if (smaller(2*z,k+1,d)) return true;
  return (2*z)%3==1 && smaller((2*z-1)/3,k+1,d+1);
}

int descent(U x, U y) {
  int n=0;
  while (y>=x && y<(U(1)<<56) && n<limit/width) {
    auto b=jumps[y&(block-1)];
    y=(y>>width)*b.step+b.low;
    ++n;
  }
  if (y<x) return n;
  W z=y;
  while (z>=x) {
    if (n>=limit/width || z>=(W(1)<<120)) std::abort();
    auto b=jumps[unsigned(z)&(block-1)];
    z=(z>>width)*b.step+b.low;
    ++n;
  }
  return n;
}

struct Stats {
  U tested=0, past4=0, past12=0, past32=0, total=0;
  int most=0;
  U first=~U(0);
  void record(int n, U x) {
    ++tested;
    past4+=(n>4); past12+=(n>12); past32+=(n>32);
    total+=n;
    if (n>most || (n==most && x<first)) { most=n; first=x; }
  }
  void add(const Stats &t) {
    tested+=t.tested; past4+=t.past4; past12+=t.past12; past32+=t.past32;
    total+=t.total;
    if (t.most>most || (t.most==most && t.first<first)) {
      most=t.most; first=t.first;
    }
  }
};

int main(int argc, char **argv) {
  if (argc!=3) throw std::invalid_argument("return_sieve bits split");
  int bits=std::stoi(argv[1]), split=std::stoi(argv[2]);
  if (bits<14 || split<8 || split>std::min(bits,max_split) || bits>43)
    throw std::invalid_argument("unsupported cutoff or split");
  setup();
  U stride=U(1)<<split, count=U(1)<<(bits-split);
  std::array<std::vector<unsigned>,mod> lifts;
  for (int a=0; a<mod; ++a) {
    for (int i=0; i<mod; ++i) {
      int r=(a+stride*i)%mod;
      if (!smaller(r ? r : mod,0,0)) lifts[a].push_back(i);
    }
  }
  extend(0,0,0,0,split);
  std::cout << "bits,split,odd,prefixes,distinct,allowed_trits,tested,after_4,after_12,after_32,jumps,max_jumps,first_max\n";
  Stats all;
  for (int d=0; d<=split; ++d) {
    auto &v=lists[d];
    if (v.empty()) continue;
    auto size=v.size();
    std::sort(v.begin(),v.end());
    auto end=std::unique(v.begin(),v.end(),[](Seed a, Seed b){return a.y==b.y;});
    v.erase(end,v.end());
    Stats ag;
    #pragma omp parallel
    {
      Stats st;
      #pragma omp for schedule(dynamic,256)
      for (std::size_t i=0; i<v.size(); ++i) {
        auto row=v[i];
        const auto &residues=lifts[row.x%mod];
        for (U offset=0; offset<count; offset+=mod) {
          for (unsigned h:residues) {
            U j=offset+h;
            if (j>=count) break;
            U x=row.x+stride*j;
            if (x<base) continue;
            // T^split(x) < (3/2)^split * (x+1), below 2^62 here.
            U y=row.y+three[d]*j;
            st.record(descent(x,y),x);
          }
        }
      }
      #pragma omp critical
      ag.add(st);
    }
    all.add(ag);
    std::cout << bits << ',' << split << ',' << d << ',' << size << ','
              << v.size() << ',' << lifts[0].size() << ',' << ag.tested << ','
              << ag.past4 << ',' << ag.past12 << ',' << ag.past32 << ','
              << ag.total << ',' << ag.most << ',' << (ag.tested ? ag.first : 0)
              << std::endl;
  }
  std::cerr << "Checked 1.." << (U(1)<<bits) << " excluding the upper endpoint. "
            << all.tested << " descent tests, maximum " << all.most
            << " jumps at " << all.first << ".\n";
}
